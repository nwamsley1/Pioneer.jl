# ©2026 Washington University
#
# This file is part of Pioneer.jl and is licensed under the
# Washington University non-commercial research license.
# See the LICENSE file in the project root for full terms.

# Conversion driver: `.wiff` -> Pioneer Arrow and/or `.scxs`, scans processed in batches on all threads,
# written in acquisition order.

using Printf

"""
    ConvertParams(; centroid = CentroidParams(), bin_scale = 4, int_scale = 10.0, zstd_level = 3,
                    format = :both, batch_scans = 4096, zt_scan = false)

- `bin_scale`: stored bin = round(bin_scale · centroid position in raw TOF units). One raw unit is ≈ 1.2 ppm
  at m/z 400, so the default 4 rounds positions to ≈ 0.3 ppm.
- `int_scale`: stored intensity = round(int_scale · intensity); centroids that round to 0 are dropped.
- `format`: `:arrow`, `:scxs` or `:both`. Both outputs hold exactly the same (quantised) peaks.
- `zt_scan`: the run is ZT Scan DIA (`convertSciex` decides per run with `detect_zt`). Its MS2 spectra are then
  de-summed (Desum.jl): outputs are named `<name>.ztd.scxs` / `<name>.ztd.arrow` and carry
  `acquisition_type = zt_scan_dia_desummed` and the Q1 bin grid. `zt_source` (`detected` / `user`) and
  `zt_detection` (`zt_detection_metadata`) are recorded with it.
"""
Base.@kwdef struct ConvertParams
    centroid::CentroidParams = CentroidParams()
    bin_scale::Int = 4
    int_scale::Float64 = 10.0
    zstd_level::Int = 3
    format::Symbol = :both
    batch_scans::Int = 4096
    zt_scan::Bool = false
    zt_source::String = "user"   # how zt_scan was decided: "detected" (detect_zt) or "user"
    zt_detection::Dict{String,String} = Dict{String,String}()   # detect_zt evidence, written into the metadata
    halve::Bool = true           # de-summing: merge neighbouring slices (1,2,1)/4 and keep every other one (halve_plan)
    # set by convert_run from the run's own measurements (de-summing only)
    center_offset::Base.RefValue{Float64} = Ref(0.0)   # added to every MS2 window centre (measured transmission centre)
    window_width::Base.RefValue{Float64} = Ref(0.0)    # > 0 replaces the written MS2 isolation width (measured FWHM)
    ion_scale::Base.RefValue{Float64} = Ref(0.0)       # non-integer ion quantum of older firmware (0 = whole multiples)
end

"Output file stem: ZT Scan DIA runs (de-summed) are named `<name>.ztd`, so they read `X.ztd.scxs` / `X.ztd.arrow`."
output_stem(name::AbstractString, zt_scan::Bool) = zt_scan ? name * ".ztd" : String(name)

"""
One worker's output for one batch, back to back: compressed blocks in `z[1:nz]`, Arrow peaks in `mz`/`it[1:np]`.
Reset (not freed) for every batch, so it grows to the largest batch and is then reused.
"""
mutable struct OutArena
    z::Vector{UInt8}; nz::Int
    mz::Vector{Float32}; it::Vector{Float32}; np::Int
end
OutArena() = OutArena(UInt8[], 0, Float32[], Float32[], 0)

"Everything one worker task owns."
mutable struct Worker
    sb::ScanBuffer
    cb::CentroidBuffer
    codec::BlockCodec
    qbin::Vector{UInt32}; qint::Vector{UInt32}
    mz::Vector{Float32}; intensity::Vector{Float32}
    t_decode::Float64; t_centroid::Float64; t_encode::Float64
    y::Vector{SparseSpec}; x::Vector{SparseSpec}; cal::Vector{NTuple{2,Float64}}   # de-summing, one sweep
    chk::DesumCheck                    # evidence that the de-summing is right (check_desum)
    ndropped::Int
    h::SparseSpec                      # the merged slice being written
    nms2::Int                          # MS2 scans emitted by process_cycle!
    arenas::NTuple{2,OutArena}         # output of the batch being computed (`arena`) and of the one being written
    arena::OutArena
end
Worker() = (a = (OutArena(), OutArena());
            Worker(ScanBuffer(), CentroidBuffer(), BlockCodec(), UInt32[], UInt32[], Float32[], Float32[], 0.0, 0.0, 0.0,
                   SparseSpec[], SparseSpec[], NTuple{2,Float64}[], DesumCheck(), 0, SparseSpec(), 0, a, a[1]))

"Start batch `bi`: the worker writes into the arena of that parity, emptied (its previous batch is written by now)."
function start_batch!(wk::Worker, bi::Int)
    a = wk.arenas[isodd(bi) ? 1 : 2]; a.nz = 0; a.np = 0; wk.arena = a
    wk
end

"One output row (both writers take the same fields)."
const ScanRow = @NamedTuple{record::Int32, cycle::Int32, experiment::Int16, ms_order::UInt8, retention_time::Float32,
                            low_mz::Float32, high_mz::Float32, tic::Float32, base_peak_mz::Float32,
                            base_peak_intensity::Float32, center_mz::Float32, isolation_width::Float32,
                            cal_a::Float64, cal_b::Float64, n_peaks::Int32}

"""
What one scan yields for the writers: its row, and where its output sits in the worker's `OutArena`: `n` peaks at
`mz`/`it[poff+1:poff+n]` (Arrow), `nz` compressed bytes at `z[zoff+1:zoff+nz]` (`.scxs`). A batch's slots are
allocated once and overwritten, so conversion allocates nothing per scan.
"""
mutable struct ScanResult
    row::ScanRow
    n::Int
    arena::OutArena
    poff::Int
    zoff::Int
    nz::Int
end
const _NO_ARENA = OutArena()
ScanResult() = ScanResult(ScanRow(ntuple(_ -> 0, 15)), 0, _NO_ARENA, 0, 0, 0)

"Round centroids to stored integers (merging equal bins, dropping zero intensity); returns the count."
function quantize!(wk::Worker, p::ConvertParams)
    cb = wk.cb; n = 0
    length(wk.qbin) < cb.n && (resize!(wk.qbin, cb.n); resize!(wk.qint, cb.n))
    @inbounds for k in 1:cb.n
        q = round(UInt32, p.bin_scale * cb.pos[k])
        v = round(UInt64, p.int_scale * cb.intensity[k])
        if n > 0 && wk.qbin[n] == q
            wk.qint[n] = UInt32(min(UInt64(wk.qint[n]) + v, typemax(UInt32)))
        elseif v > 0
            n += 1; wk.qbin[n] = q; wk.qint[n] = UInt32(min(v, typemax(UInt32)))
        end
    end
    n
end

"""
    centroid_base_peak(wk, n, p, a, b) -> (mz, intensity)

The scan's base peak: its most intense stored centroid (`wk.qbin[1:n]`, `wk.qint[1:n]`), with m/z and intensity
computed exactly as both outputs decode them, so it equals the maximum of the scan's peak list (centroid units,
like the `.tdfs` base peak). `(NaN32, 0f0)` for a scan with no centroids.
"""
function centroid_base_peak(wk::Worker, n::Int, p::ConvertParams, a::Float64, b::Float64)
    n == 0 && return NaN32, 0f0
    k = argmax(view(wk.qint, 1:n))
    Float32(bin_to_mz(Float64(wk.qbin[k]) / p.bin_scale, a, b)), Float32(wk.qint[k] / p.int_scale)
end

function process_scan!(res::ScanResult, wk::Worker, run::WiffRun, r::Int, p::ConvertParams, want_arrow::Bool,
                       want_scxs::Bool)
    t0 = time_ns()
    read_scan!(wk.sb, run, r)
    t1 = time_ns()
    finish_scan!(res, wk, run, r, p, want_arrow, want_scxs, t0, t1)
end

"Centroid, quantise and encode the spectrum in `wk.sb` as record `r`, into `res`."
function finish_scan!(res::ScanResult, wk::Worker, run::WiffRun, r::Int, p::ConvertParams, want_arrow::Bool,
                      want_scxs::Bool, t0::UInt64, t1::UInt64; label_center::Float64 = NaN)
    centroid!(wk.cb, wk.sb, p.centroid)
    t2 = time_ns()
    n = quantize!(wk, p)
    a, b = wk.sb.cal_a, wk.sb.cal_b
    ar = wk.arena
    res.n = n; res.arena = ar; res.poff = ar.np; res.zoff = ar.nz; res.nz = 0
    if want_arrow
        o = ar.np
        _grow!(ar.mz, o + n); _grow!(ar.it, o + n)
        mz = ar.mz; it = ar.it
        @inbounds for k in 1:n
            mz[o+k] = Float32(bin_to_mz(Float64(wk.qbin[k]) / p.bin_scale, a, b))
            it[o+k] = Float32(wk.qint[k] / p.int_scale)
        end
        ar.np = o + n
    end
    if want_scxs
        nz = encode_block!(wk.codec, wk.qbin, wk.qint, n, p.zstd_level)
        _grow!(ar.z, ar.nz + nz); copyto!(ar.z, ar.nz + 1, wk.codec.zbuf, 1, nz)
        ar.nz += nz; res.nz = nz
    end
    t3 = time_ns()
    wk.t_decode += (t1 - t0) / 1e9; wk.t_centroid += (t2 - t1) / 1e9; wk.t_encode += (t3 - t2) / 1e9
    cyc, ex = cycle_experiment(run, r)
    w = window(run, r); lo, hi = scan_range(run, r)
    bp_mz, bp_int = centroid_base_peak(wk, n, p, a, b)
    row = (record = Int32(r), cycle = Int32(cyc), experiment = Int16(ex), ms_order = UInt8(ex == 1 ? 1 : 2),
           retention_time = Float32(retention_time_min(run, r)), low_mz = Float32(lo), high_mz = Float32(hi),
           tic = Float32(run.index.tic[r]),
           base_peak_mz = bp_mz, base_peak_intensity = bp_int,
           center_mz = w === nothing ? NaN32 : Float32((isnan(label_center) ? center(w) : label_center) + p.center_offset[]), isolation_width = w === nothing ? NaN32 : Float32(p.window_width[] > 0 ? p.window_width[] : width(w)),
           cal_a = a, cal_b = b, n_peaks = Int32(n))
    res.row = row
    res
end

"""
    read_sweep!(wk, run, c; ion_scale = 0.0) -> Vector{SparseSpec}

Decode the MS2 records of cycle `c` into `wk.y` in experiment order (= ascending Q1, checked by the caller) and keep
each record's calibration in `wk.cal`. With a non-integer `ion_scale` q (older firmware, `measure_ion_scale`), each
value is replaced by its ion count round(v / q) times the nominal quantum round(q), so the recurrence is exact.
"""
function read_sweep!(wk::Worker, run::WiffRun, c::Int; ion_scale::Float64 = 0.0)
    E = experiments_per_cycle(run); nq = E - 1
    while length(wk.y) < nq; push!(wk.y, SparseSpec()); push!(wk.x, SparseSpec()); end
    resize!(wk.cal, nq)
    Q = round(Int, ion_scale)
    for e in 2:E
        r = (c - 1) * E + e
        read_scan!(wk.sb, run, r)
        _set!(wk.y[e-1], wk.sb)
        ion_scale > 0 && counts_to_nominal!(wk.y[e-1], ion_scale, Q)
        wk.cal[e-1] = (wk.sb.cal_a, wk.sb.cal_b)
    end
    view(wk.y, 1:nq)
end

const ZT_REPEAT_THRESHOLD = 0.3   # repeat share at or above which a run is ZT Scan DIA (detect_zt)
const ZT_DETECT_SWEEPS = 5        # cycles read, spread over the cycles that hold MS2 data
const ZT_DETECT_MIN_POINTS = 1000 # fewer compared points: too little data to call it ZT
const ZT_DETECT_VERSION = "1"

"Number of (bin, value) points of `a` found exactly (same bin, same value) in `b`; both sorted by bin."
function _exact_repeats(a::SparseSpec, b::SparseSpec)
    i = j = 1; m = 0
    @inbounds while i <= a.n && j <= b.n
        ka = a.bin[i]; kb = b.bin[j]
        if ka == kb
            a.val[i] == b.val[j] && (m += 1); i += 1; j += 1
        elseif ka < kb
            i += 1
        else
            j += 1
        end
    end
    m
end

"""
    detect_zt(run) -> (zt, repeat_share, chance_share, n_points, n_cycles)

Whether `run` is ZT Scan DIA, from its data alone (the `.wiff` does not record the scan mode, and the window table
cannot tell: a ZT method need not have any particular table, and stepped nSWATH has hundreds of contiguous narrow
windows too). ZT stores every MS2 spectrum as a moving sum of the ions of the last few Q1 steps (Desum.jl), so one
ion appears with the same raw TOF bin and the same integer value in several consecutive MS2 scans. SWATH counts
each window's ions separately: such exact repeats happen only by chance.

`repeat_share`: the fraction of the (bin, value) points of MS2 scan k found exactly in scan k + 1, over the MS2
scans of `ZT_DETECT_SWEEPS` cycles spread over the run (MS2 experiments in acquisition order); `chance_share`: the
same against the scan half a cycle later. ZT when `repeat_share >= ZT_REPEAT_THRESHOLD` with at least
`ZT_DETECT_MIN_POINTS` points compared. Raw values are compared, so it holds whatever the ion quantum (whole or
rescaled counts).

ZT Scan DIA runs score far above the threshold and SWATH runs (variable and contiguous narrow windows) far
below it.
"""
function detect_zt(run::WiffRun)
    E = experiments_per_cycle(run); nq = E - 1; ncyc = length(run) ÷ E
    none = (zt = false, repeat_share = 0.0, chance_share = 0.0, n_points = 0, n_cycles = 0)
    nq >= 2 || return none
    # cycles holding at least half as many non-empty MS2 scans as the fullest one (runs can have empty stretches)
    filled = [count(e -> run.index.block_size[(c-1)*E+e] > 0, 2:E) for c in 1:ncyc]
    (isempty(filled) || maximum(filled) < 2) && return none
    full = [c for c in 1:ncyc if filled[c] >= maximum(filled) / 2]
    picks = unique(full[clamp.(round.(Int, length(full) .* range(0.2, 0.8; length = ZT_DETECT_SWEEPS)), 1, length(full))])
    wk = Worker(); half = max(2, nq ÷ 2)
    hit = tot = chit = ctot = 0
    for c in picks
        y = read_sweep!(wk, run, c)
        for k in 1:nq-1
            hit += _exact_repeats(y[k], y[k+1]); tot += y[k].n
            if k + half <= nq
                chit += _exact_repeats(y[k], y[k+half]); ctot += y[k].n
            end
        end
    end
    close_scan!(wk.sb)
    share = hit / max(tot, 1); chance = chit / max(ctot, 1)
    (zt = tot >= ZT_DETECT_MIN_POINTS && share >= ZT_REPEAT_THRESHOLD, repeat_share = share, chance_share = chance,
     n_points = tot, n_cycles = length(picks))
end

detect_zt(wiff::AbstractString; sample::Integer = 1) = detect_zt(WiffRun(wiff; sample = sample))

"The detection result as file metadata (`zt_detect_*`)."
zt_detection_metadata(d) = Dict{String,String}(
    "zt_detect_repeat_share" => @sprintf("%.4f", d.repeat_share), "zt_detect_chance_share" => @sprintf("%.4f", d.chance_share),
    "zt_detect_points" => string(d.n_points), "zt_detect_cycles" => string(d.n_cycles),
    "zt_detect_threshold" => string(ZT_REPEAT_THRESHOLD), "zt_detect_result" => d.zt ? "zt_scan_dia" : "not_zt",
    "zt_detect_version" => ZT_DETECT_VERSION)

"""
    process_cycle!(wk, run, c, p, want_arrow, want_scxs, box, check_repeats, slot)

De-sum cycle `c` and write every non-empty record of it, MS1 unchanged and MS2 de-summed, into `slot(r)` (the output
slot of record `r`). The evidence `check_desum` judges the de-summing by is collected in `wk.chk`: negative signal for
every sweep, and with `check_repeats` also the points of x_q repeated in x_{q-box}.

The sweep is streamed through a few reused spectra rather than held whole: x_q = y_q - y_{q-1} + x_{q-box} needs the
current and previous summed spectra and the last `box` de-summed slices (a ring of `box + 2`), and a merged slice
x'_i = (x_{i-1} + 2x_i + x_{i+1}) / 4 is written as soon as x_{i+1} exists. The ring keeps the slices unclipped (the
recurrence needs them as they are); merging and output read negative values as 0, which is what clipping them gives.
The result is the same as de-summing the whole sweep, clipping, then halving (`desum_sweep!`, `halve_sweep!`).
"""
function process_cycle!(wk::Worker, run::WiffRun, c::Int, p::ConvertParams, want_arrow::Bool, want_scxs::Bool,
                        box::Int, check_repeats::Bool, slot)
    E = experiments_per_cycle(run); r1 = (c - 1) * E + 1; nq = E - 1
    isempty_scan(run, r1) || process_scan!(slot(r1), wk, run, r1, p, want_arrow, want_scxs)   # MS1 as is
    R = box + 2
    while length(wk.x) < R; push!(wk.x, SparseSpec()); end
    while length(wk.y) < 2; push!(wk.y, SparseSpec()); end
    length(wk.cal) < nq && resize!(wk.cal, nq)
    ion_scale = p.ion_scale[]; Q = round(Int, ion_scale)
    xs(j) = wk.x[mod1(j, R)]
    chk = wk.chk; nneg = 0; sneg = 0; spos = 0
    for q in 1:nq
        t0 = time_ns()
        r = r1 + q
        yq = wk.y[mod1(q, 2)]
        read_scan!(wk.sb, run, r)
        _set!(yq, wk.sb)
        ion_scale > 0 && counts_to_nominal!(yq, ion_scale, Q)
        wk.cal[q] = (wk.sb.cal_a, wk.sb.cal_b)
        xq = merge3!(xs(q), yq, 1, q > 1 ? wk.y[mod1(q - 1, 2)] : _EMPTY_SPEC, -1, q > box ? xs(q - box) : _EMPTY_SPEC, 1)
        @inbounds for k in 1:xq.n
            v = xq.val[k]
            v < 0 ? (nneg += 1; sneg -= v) : (spos += v)
        end
        check_repeats && q > box && (chk.nrepeat += _exact_repeats(xq, xs(q - box)); chk.ncompared += xq.n)
        if !p.halve
            _emit_slice!(slot, wk, run, r1, q, xq, nothing, p, want_arrow, want_scxs, t0)
        else
            i = isodd(q) && q >= 3 ? q - 1 : (q == nq && iseven(q) ? q : 0)     # the merged slice complete now
            if i > 0
                parts = ((i - 1, 1), (i, 2), i < nq ? (i + 1, 1) : (0, 0))        # = halve_plan(nq) entry for i
                h = merge3!(wk.h, xs(i - 1), 1, xs(i), 2, i < nq ? xs(i + 1) : _EMPTY_SPEC, parts[3][2], Val(true))
                _emit_slice!(slot, wk, run, r1, i, h, parts, p, want_arrow, want_scxs, t0)
            end
        end
    end
    add_sweep!(chk, c, nneg, sneg, spos)
    nothing
end

# Write de-summed slice `s` (or merged slice `parts`) of the sweep starting at record r1 as record r1 + q.
function _emit_slice!(slot, wk::Worker, run::WiffRun, r1::Int, q::Int, s::SparseSpec, parts, p::ConvertParams,
                      want_arrow::Bool, want_scxs::Bool, t0::UInt64)
    r = r1 + q
    if isempty_scan(run, r)
        s.n > 0 && (wk.ndropped += 1)    # an empty record keeps no output row, as without de-summing
        return nothing
    end
    W = parts === nothing ? 1 : halve_weight(parts)     # merged slices: back to the single-slice scale
    lc = parts === nothing ? NaN : halve_center(parts, j -> center(window(run, r1 + j)))
    sb = wk.sb; m = 0
    _grow!(sb.bin, s.n); _grow!(sb.intensity, s.n)
    @inbounds for i in 1:s.n
        v = s.val[i]
        v > 0 && (m += 1; sb.bin[m] = s.bin[i]; sb.intensity[m] = UInt32(W == 1 ? v : max(1, round(Int64, v / W))))
    end
    sb.n = m; sb.cal_a, sb.cal_b = wk.cal[q]
    wk.nms2 += 1
    finish_scan!(slot(r), wk, run, r, p, want_arrow, want_scxs, t0, time_ns(); label_center = lc)
    nothing
end

"""
    measure_desum(run; log) -> (quantum, box, transmission)

Measure the ion quantum and the box length on three sweeps (a third, half and two thirds into the cycles that hold MS2 data) and check
the Q1 order; then the Q1 transmission of one de-summed slice on six sweeps (`measure_transmission`). Throws
(stopping the conversion) when the run cannot be de-summed exactly or shows no transmission peak.
"""
function measure_desum(run::WiffRun; log::IO = stdout, halve::Bool = false)
    issorted(run.windows; by = w -> w.lo) ||
        throw(ArgumentError("ZT de-summing: the MS2 experiments are not in ascending Q1 order"))
    E = experiments_per_cycle(run); ncyc = length(run) ÷ E
    # measured inside the cycles that hold MS2 data (all of them in a normal run; a truncated run keeps only some)
    has_ms2(c) = any(r -> run.index.block_size[r] > 0, ((c - 1) * E + 2):(c * E))
    f = something(findfirst(has_ms2, 1:ncyc), 1); l = something(findlast(has_ms2, 1:ncyc), ncyc); m = l - f + 1
    cs = unique(clamp.(f - 1 .+ (m ÷ 3, m ÷ 2, 2m ÷ 3, m ÷ 4, 3m ÷ 5, 3m ÷ 4), f, l))
    # one sweep in memory at a time (read again for each measurement: a sweep is a few MB on disk), in reused buffers
    wk = Worker()
    # the positive values of the first three sweeps (all measure_ion_scale uses), at their exact size: counted, then read again
    npos = sum(count(>(0), view(s.val, 1:s.n)) for c in cs[1:min(3, end)] for s in read_sweep!(wk, run, c); init = 0)
    vals = Vector{Int64}(undef, npos); k = 0
    for c in cs[1:min(3, end)], s in read_sweep!(wk, run, c), i in 1:s.n
        s.val[i] > 0 && (vals[k += 1] = s.val[i])
    end
    q, quantum, rate = measure_ion_scale(vals, run.method_name)
    vals = nothing
    ion_scale = q == quantum ? 0.0 : q
    # older firmware: rescaled counts; work on counts x nominal quantum from here on
    sweep(c) = (y = read_sweep!(wk, run, c); ion_scale > 0 && foreach(s -> counts_to_nominal!(s, q, quantum), y); y)
    if ion_scale > 0
        @printf(log, "ZT de-summing: values are rescaled ion counts, q = %.5f = %d x %g/%g (Q1 scan rate in the method name); converted to counts x %d\n",
                q, quantum, rate, round(quantum * rate / q), quantum)
    end
    lengths = Dict{Int,Int}(); st = BoxScratch()
    for c in cs[1:min(3, end)]
        measure_box_add!(lengths, st, sweep(c), quantum)
    end
    box, share, n = measure_box_result(lengths)
    @printf(log, "ZT de-summing: ion quantum %d, box %d Q1 steps (%.1f %% of %d isolated single-ion runs)\n",
            quantum, box, 100share, n)
    # Q1 transmission of single and (with halving) merged slices, from one de-summing of each sweep
    cens = [center(w) for w in run.windows]; nq = E - 1
    x = [SparseSpec() for _ in 1:nq]
    t1 = transmission_acc(cens, nq; box = box); t2 = halve ? transmission_acc(cens, nq; box = box, halve = true) : nothing
    # an empty record keeps the calibration of the record read before it (read_scan!), which can label a merged slice:
    # read the sweeps in order from no calibration, as when they were read once for all measurements
    wk.sb.cal_a = NaN; wk.sb.cal_b = NaN
    for c in cs
        desum_sweep!(x, sweep(c), box)
        transmission_add!(t1, x, view(wk.cal, 1:nq))
        halve && transmission_add!(t2, x, view(wk.cal, 1:nq))
    end
    close_scan!(wk.sb)
    tr = transmission_result(t1)
    @printf(log, "ZT de-summing: slice transmission centre %+.3f Da (half-max midpoint; signal mean %+.3f) from the labelled centre, FWHM %.2f, 90%% %.2f, 99%% %.2f Da (peak/background %.1f)\n",
            tr.hm_center, tr.offset, tr.fwhm, tr.w90, tr.w99, tr.signal_to_bg)
    if halve                # the written geometry is that of the merged slices: measure it on them
        tr = transmission_result(t2)
        @printf(log, "ZT de-summing: halved %d -> %d MS2 slices per cycle; merged-slice transmission centre %+.3f Da (half-max midpoint; signal mean %+.3f) from the merged labelled centre, FWHM %.2f, 90%% %.2f, 99%% %.2f Da (peak/background %.1f)\n",
                length(cens), length(t2.plan), tr.hm_center, tr.offset, tr.fwhm, tr.w90, tr.w99, tr.signal_to_bg)
    end
    quantum, box, tr, ion_scale
end

"""
    convert_run(wiff, out_dir; params = ConvertParams(), name = <file stem>, sample = 1, log = stdout)
    convert_run(run::WiffRun, out_dir; params, name, log)
        -> (arrow = path | nothing, scxs = path | nothing, timings)

The second form converts a run that is already open (`convertSciex` opens each run once for detection and
conversion; the precompile workload passes a synthetic in-memory run).
"""
function convert_run(wiff::AbstractString, out_dir::AbstractString; params::ConvertParams = ConvertParams(),
                 name::Union{Nothing, AbstractString} = nothing, sample::Integer = 1, log::IO = stdout)
    t_start = time()
    convert_run(WiffRun(wiff; sample = sample), out_dir; params = params, name = name, log = log, t_start = t_start)
end

function convert_run(run::WiffRun, out_dir::AbstractString; params::ConvertParams = ConvertParams(),
                 name::Union{Nothing, AbstractString} = nothing, log::IO = stdout, t_start::Float64 = time())
    p = params
    p.format in (:arrow, :scxs, :both) || throw(ArgumentError("format must be :arrow, :scxs or :both"))
    t_open = time() - t_start
    wiff = run.wiff_path; sample = run.sample
    name === nothing && (name = splitext(basename(wiff))[1])
    records = [r for r in 1:length(run) if run.index.block_size[r] > 0]
    mkpath(out_dir)
    want_arrow = p.format in (:arrow, :both); want_scxs = p.format in (:scxs, :both)
    # decided by the caller (convertSciex: detect_zt, or an override); checked before any file is written
    acq = acquisition_metadata(run; zt_scan = p.zt_scan, source = p.zt_source)
    merge!(acq, p.zt_detection)
    stem = output_stem(name, p.zt_scan)
    quantum, box, tr, ion_scale = p.zt_scan ? measure_desum(run; log = log, halve = p.halve) : (0, 0, nothing, 0.0)
    p.ion_scale[] = ion_scale
    if p.zt_scan
        # Each de-summed slice is written as an ordinary (overlapping) DIA window: centre = midpoint of the measured
        # half-maximum range, width = measured FWHM, so standard DIA code (quad tuning, MS1 window features, fragment
        # index choice) sees the true geometry. The labelled step width is kept in zt_desum_label_width_mz.
        acq["acquisition_type"] = "zt_scan_dia_desummed"
        acq["zt_desum_box"] = string(box); acq["zt_desum_quantum"] = string(quantum)
        ion_scale > 0 && (acq["zt_desum_ion_scale"] = @sprintf("%.6f", ion_scale))   # stored value = round(count * this)
        off = tr.hm_center
        acq["zt_desum_center_offset_mz"] = string(off); acq["zt_desum_fwhm_mz"] = string(tr.fwhm)
        acq["zt_desum_mean_offset_mz"] = string(tr.offset); acq["zt_desum_hm_center_mz"] = string(tr.hm_center)
        acq["zt_desum_label_width_mz"] = string(width(first(run.windows)))
        p.window_width[] = tr.fwhm
        acq["zt_desum_w90_mz"] = string(tr.w90); acq["zt_desum_w99_mz"] = string(tr.w99)
        p.center_offset[] = off
        acq["zt_desum_halve"] = p.halve ? "tri" : "none"
        if p.halve
            # the Q1 lattice the search sees is that of the merged slices (step doubles)
            cens = [center(w) for w in run.windows]; plan = halve_plan(length(cens))
            mc = [halve_center(pt, cens) for (_, pt) in plan]
            for k in ("q1_bin_step_mz", "q1_bins_per_cycle", "q1_first_bin_center_mz", "q1_last_bin_center_mz", "q1_bin_dwell_ms")
                haskey(acq, k) && (acq["zt_desum_unhalved_" * k] = acq[k])
            end
            acq["q1_bin_step_mz"] = string((mc[end] - mc[1]) / (length(mc) - 1))
            acq["q1_bins_per_cycle"] = string(length(mc))
            acq["q1_first_bin_center_mz"] = string(mc[1]); acq["q1_last_bin_center_mz"] = string(mc[end])
            haskey(acq, "q1_bin_dwell_ms") && (acq["q1_bin_dwell_ms"] = string(2 * parse(Float64, acq["q1_bin_dwell_ms"])))
        end
    end
    arrow_path = want_arrow ? joinpath(out_dir, stem * ".arrow") : nothing
    scxs_path = want_scxs ? joinpath(out_dir, stem * ".scxs") : nothing
    cp = p.centroid
    meta = Dict{String, Any}(
        "source" => basename(wiff), "source_scan" => basename(run.scan_path), "sample" => sample,
        "n_records" => length(run), "n_windows" => length(run.windows),
        "windows" => [[w.lo, w.hi] for w in run.windows], "scan_ranges" => [[lo, hi] for (lo, hi) in run.scan_ranges],
        "centroid" => Dict(string(f) => string(getfield(cp, f)) for f in fieldnames(CentroidParams)),
        "bin_scale" => p.bin_scale, "int_scale" => p.int_scale, "zstd_level" => p.zstd_level,
        "mz_formula" => "(cal_a * (stored_bin / bin_scale / 40 - cal_b))^2",
        "converter" => "Pioneer.jl $(pkgversion(parentmodule(@__MODULE__))) (SciexWiff, from e4d9097)", "converted_at" => Libc.strftime("%Y-%m-%dT%H:%M:%SZ", time()))
    # the acquisition facts (e.g. `acquisition_type = zt_scan_dia_desummed`) go into both outputs, so a search can tell
    # the acquisition from the file alone
    merge!(meta, acq)
    @printf(log, "acquisition mode: %s (%s: %s)\n", acq["acquisition_mode"], acq["acquisition_mode_source"],
            acq["acquisition_mode_evidence"])
    aw = want_arrow ? PioneerArrowWriter(arrow_path; metadata = merge(Dict("source" => basename(wiff), "converter" => meta["converter"],
        "centroid" => string(cp), "bin_scale" => string(p.bin_scale), "int_scale" => string(p.int_scale)), acq)) : nothing
    sw = want_scxs ? ScxsWriter(scxs_path, meta) : nothing

    nt = Threads.nthreads()
    workers = [Worker() for _ in 1:nt]
    # double-buffered: the main task writes batch i while the workers compute batch i+1
    t_write_arrow = 0.0; t_write_scxs = 0.0; t_compute = 0.0; npk = 0
    function write_batch(results, order)
        ta = 0.0; ts = 0.0; np = 0
        for j in order
            res = results[j]; np += res.n; ar = res.arena
            if want_arrow
                t0 = time()
                write_scan!(aw, res.row, view(ar.mz, res.poff+1:res.poff+res.n), view(ar.it, res.poff+1:res.poff+res.n), res.n)
                ta += time() - t0
            end
            if want_scxs
                t0 = time(); write_scan!(sw, res.row, view(ar.z, res.zoff+1:res.zoff+res.nz)); ts += time() - t0
            end
        end
        (ta, ts, np)
    end
    writer = nothing
    if p.zt_scan
        E = experiments_per_cycle(run); ncyc = length(run) ÷ E
        per = max(2nt, p.batch_scans ÷ E)                       # cycles per batch
        # double-buffered output slots, allocated once; `filled` marks the records a batch wrote (Vector{Bool}:
        # threads write different elements)
        bufs = ([ScanResult() for _ in 1:per*E], [ScanResult() for _ in 1:per*E])
        fills = (fill(false, per * E), fill(false, per * E)); orders = (Int[], Int[])
        for (bi, cstart) in enumerate(1:per:ncyc)
            cyc = cstart:min(cstart + per - 1, ncyc)
            results = bufs[isodd(bi) ? 1 : 2]; filled = fills[isodd(bi) ? 1 : 2]; order = orders[isodd(bi) ? 1 : 2]
            fill!(filled, false); foreach(w -> start_batch!(w, bi), workers)
            tc = time()
            next = Threads.Atomic{Int}(1)
            @sync for t in 1:nt
                Threads.@spawn begin
                    wk = workers[t]
                    while true
                        j = Threads.atomic_add!(next, 1)
                        j > length(cyc) && break
                        c = cyc[j]
                        process_cycle!(wk, run, c, p, want_arrow, want_scxs, box, c % DESUM_REPEAT_EVERY == 1,
                                       r -> (k = r - (cstart - 1) * E; filled[k] = true; results[k]))
                    end
                end
            end
            t_compute += time() - tc
            if writer !== nothing
                ta, ts, np = fetch(writer); t_write_arrow += ta; t_write_scxs += ts; npk += np
            end
            empty!(order); for k in eachindex(filled); filled[k] && push!(order, k); end   # acquisition order
            writer = Threads.@spawn write_batch(results, order)
        end
        d = check_desum([w.chk for w in workers])
        @printf(log, "ZT de-summing check %s: %d of %d sweeps with negative signal (%d values, %.4f %% of all signal), %.1f %% of points repeated one box back; %d records with no block dropped\n",
                d.error === nothing ? (isempty(d.bad) ? "passed" : "passed with warnings") : "FAILED", length(d.bad), d.nsweeps,
                d.nneg, 100 * d.negative_share, 100 * d.repeat_share, sum(w.ndropped for w in workers))
        if d.error !== nothing
            # nothing usable was written: remove it, so a search cannot pick it up
            writer === nothing || fetch(writer)
            foreach(w -> close_scan!(w.sb), workers)
            want_scxs && (close(sw.blocks); rm(scxs_path; force = true, recursive = true))
            want_arrow && (close(aw); rm(arrow_path; force = true))
            throw(ErrorException("$name: $(d.error)"))
        end
        isempty(d.bad) || @warn "$name: $(length(d.bad)) of $(d.nsweeps) ZT sweeps did not de-sum cleanly (MS2 records " *
            "missing or damaged?); their MS2 spectra after that point in the sweep are unreliable. Cycles (minutes): " *
            join(["$c ($(round(retention_time_min(run, (c - 1) * E + 1); digits = 2)))" for c in first(d.bad, 10)], ", ") *
            (length(d.bad) > 10 ? ", ..." : "")
        merge!(meta, Dict("zt_desum_sweeps" => string(d.nsweeps), "zt_desum_sweeps_failed" => string(length(d.bad)),
                          "zt_desum_negative_share" => @sprintf("%.6f", d.negative_share),
                          "zt_desum_repeat_share" => @sprintf("%.4f", d.repeat_share)))   # meta.json is written at close
        @printf(log, "ZT de-summing: %d MS2 scans written (halved: %s)\n", sum(w.nms2 for w in workers), p.halve)
    end
    p.zt_scan || (bufs = ([ScanResult() for _ in 1:p.batch_scans], [ScanResult() for _ in 1:p.batch_scans]))
    for (bi, bstart) in enumerate(p.zt_scan ? (1:0) : 1:p.batch_scans:length(records))
        batch = bstart:min(bstart + p.batch_scans - 1, length(records))
        results = bufs[isodd(bi) ? 1 : 2]
        foreach(w -> start_batch!(w, bi), workers)
        tc = time()
        next = Threads.Atomic{Int}(1)
        @sync for t in 1:nt
            Threads.@spawn begin
                wk = workers[t]
                while true
                    j = Threads.atomic_add!(next, 1)
                    j > length(batch) && break
                    process_scan!(results[j], wk, run, records[batch[j]], p, want_arrow, want_scxs)
                end
            end
        end
        t_compute += time() - tc
        if writer !== nothing                      # the previous batch must be written before this one
            ta, ts, np = fetch(writer); t_write_arrow += ta; t_write_scxs += ts; npk += np
        end
        writer = Threads.@spawn write_batch(results, 1:length(batch))
    end
    if writer !== nothing
        ta, ts, np = fetch(writer); t_write_arrow += ta; t_write_scxs += ts; npk += np
    end
    foreach(w -> close_scan!(w.sb), workers)
    tc = time(); want_arrow && close(aw); t_write_arrow += time() - tc
    tc = time(); want_scxs && close(sw); t_write_scxs += time() - tc
    total = time() - t_start
    timings = (open = t_open, compute_wall = t_compute, write_arrow = t_write_arrow, write_scxs = t_write_scxs, total = total,
               cpu_decode = sum(w.t_decode for w in workers), cpu_centroid = sum(w.t_centroid for w in workers),
               cpu_encode = sum(w.t_encode for w in workers), threads = nt, n_scans = length(records), n_peaks = npk)
    @printf(log, "%s: %d scans, %d centroids | open %.2f s, compute %.2f s (CPU decode %.2f, centroid %.2f, quantize+encode %.2f), write arrow %.2f s, scxs %.2f s | total %.2f s on %d threads\n",
        basename(wiff), length(records), npk, t_open, t_compute, timings.cpu_decode, timings.cpu_centroid, timings.cpu_encode,
        t_write_arrow, t_write_scxs, total, nt)
    want_arrow && @printf(log, "  wrote %s (%.1f MB)\n", arrow_path, filesize(arrow_path) / 1e6)
    want_scxs && @printf(log, "  wrote %s (%.1f MB)\n", scxs_path, sum(filesize(joinpath(scxs_path, f)) for f in readdir(scxs_path)) / 1e6)
    (arrow = arrow_path, scxs = scxs_path, timings = timings)
end

