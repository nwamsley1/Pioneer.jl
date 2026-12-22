# ©2026 Washington University
#
# This file is part of Pioneer.jl and is licensed under the
# Washington University non-commercial research license.
# See the LICENSE file in the project root for full terms.

# A synthetic ZT Scan DIA run, built in memory as a `WiffRun`: what `convert_run` sees after opening a real `.wiff`,
# without a compound file on disk. Used by the precompile workload (src/build/synthetic_zt.jl) and the tests, so the
# ZT-only conversion code (detection, de-summing, halving) runs on data that obeys the instrument's rules:
#
#   - each cycle is one MS1 scan, then one MS2 scan per Q1 step, in ascending Q1 order;
#   - x_j, the ions of step j, are counted ions (whole numbers) times one ion `quantum`: precursor fragments and some
#     unfragmented precursor, scaled by a triangular Q1 transmission around the step centre (+ `trans_offset`),
#     plus isolated single noise ions;
#   - every stored MS2 spectrum is the moving sum y_q = x_q + x_{q-1} + ... + x_{q-box+1} within the sweep;
#   - spectra are written as `.wiff.scan` blocks (calibration metadata + delta/intensity tokens, ScanFile.jl).

using Random

const SYNTH_CAL_A = 4.8e-4      # m/z = (a (bin / 40 - b))^2 with b = 0: one raw unit is ~1.2 ppm at m/z 400
const SYNTH_BIN_STEP = 8        # bins per delta unit, as on the ZenoTOF

_synth_bin(mz::Float64) = UInt32(SYNTH_BIN_STEP * round(Int, 40 * sqrt(mz) / SYNTH_CAL_A / SYNTH_BIN_STEP))

"Add `n` ions of m/z `mz` to `acc` (bin => count): half on the nearest bin, a quarter on each neighbour."
function _synth_add!(acc::Dict{UInt32,Int}, mz::Float64, n::Int)
    n > 0 || return acc
    b = _synth_bin(mz); n0 = n - 2 * (n ÷ 4); n1 = n ÷ 4
    acc[b] = get(acc, b, 0) + n0
    if n1 > 0
        acc[b - SYNTH_BIN_STEP] = get(acc, b - SYNTH_BIN_STEP, 0) + n1
        acc[b + SYNTH_BIN_STEP] = get(acc, b + SYNTH_BIN_STEP, 0) + n1
    end
    acc
end

"Counted ions with mean `lam`: floor(lam + U), so small means give the single ions real data has."
_synth_count(rng::AbstractRNG, lam::Float64) = lam > 0 ? floor(Int, lam + rand(rng)) : 0

"Append one block (calibration metadata, marker, tokens, 0xff padding) for sorted `bins` / `vals`; returns (ff, size)."
function _synth_block!(io::IOBuffer, bins::Vector{UInt32}, vals::Vector{Int64})
    write(io, UInt8(20), UInt8(0x0a), UInt8(0x12), UInt8(0x09), htol(SYNTH_CAL_A), UInt8(0x11), htol(0.0))
    ff = position(io)
    start = bins[1] - UInt32(SYNTH_BIN_STEP)
    write(io, 0xff, 0xff, 0xff, 0xff, htol(start), 0x00)
    prev = start
    for k in eachindex(bins)
        d = Int((bins[k] - prev) ÷ SYNTH_BIN_STEP); prev = bins[k]
        if d == 1
        elseif d <= 124
            write(io, UInt8(0x7f + d))
        elseif d <= 256
            write(io, 0xfc, UInt8(d - 1))
        elseif d <= 65536
            write(io, 0xfd, htol(UInt16(d - 1)))
        else
            write(io, 0xfe, htol(UInt32(d - 1)))
        end
        v = vals[k]
        if v <= 0x7b
            write(io, UInt8(v))
        elseif v <= 0xff
            write(io, 0x7c, UInt8(v))
        elseif v <= 0xffff
            write(io, 0x7d, htol(UInt16(v)))
        else
            write(io, 0x7e, htol(UInt32(v)))
        end
    end
    while (position(io) - ff) % 4 != 0
        write(io, 0xff)
    end
    ff, position(io) - ff
end

"""
    synthetic_zt_run(precursors; q1_lo, q1_hi, step = 1.0, box = 5, quantum = 100, cycle_s = 1.0, minutes = 2.0,
                     sigma_s = 4.0, trans_half = 2.5, trans_offset = 1.0, precursor_share = 0.2, noise_ions = 60,
                     seed = 1, name = "synthetic_zt") -> WiffRun

`precursors`: items with fields `mz`, `charge`, `rt_min`, `abundance` (expected ions of the most intense fragment at
the elution apex, at full transmission), `frag_mz` and `frag_int` (relative, max 1). Q1 steps of width `step` cover
`[q1_lo, q1_hi]`; the method name carries the scan rate (`step / dwell`) as real ZT method names do.
"""
function synthetic_zt_run(precursors; q1_lo::Real, q1_hi::Real, step::Real = 1.0, box::Int = 5, quantum::Int = 100,
                          cycle_s::Real = 1.0, minutes::Real = 2.0, sigma_s::Real = 4.0, trans_half::Real = 2.5,
                          trans_offset::Real = 1.0, precursor_share::Real = 0.2, noise_ions::Int = 60, seed::Int = 1,
                          name::AbstractString = "synthetic_zt")
    rng = Xoshiro(seed)
    centers = collect(Float64(q1_lo):Float64(step):Float64(q1_hi))
    nq = length(centers); E = nq + 1; ncyc = round(Int, 60minutes / cycle_s)
    windows = [SwathWindow(c - step / 2, c + step / 2) for c in centers]
    dwell = cycle_s / E
    io = IOBuffer(); write(io, zeros(UInt8, SCAN_FILE_HEADER))
    n = ncyc * E
    off = zeros(Int64, n); sz = zeros(Int32, n); ms = zeros(Int64, n)
    rt = zeros(n); tic = zeros(n); bpi = zeros(n); bpb = zeros(n)
    acc = Dict{UInt32,Int}()
    x = [Dict{UInt32,Int}() for _ in 1:nq]
    function emit!(r, d::Dict{UInt32,Int}, t_s)
        rt[r] = 1000t_s; ms[r] = position(io)
        isempty(d) && (off[r] = position(io); return)
        bins = sort!(collect(keys(d))); vals = Int64[quantum * d[b] for b in bins]
        off[r], s = _synth_block!(io, bins, vals); sz[r] = s
        tic[r] = sum(vals); k = argmax(vals); bpi[r] = vals[k]; bpb[r] = bins[k]
    end
    lo_bin, hi_bin = sqrt(150.0), sqrt(1500.0)
    for c in 1:ncyc
        t0 = (c - 1) * cycle_s
        elu = [exp(-0.5 * ((t0 - 60p.rt_min) / sigma_s)^2) for p in precursors]
        live = findall(>(1e-3), elu)
        # MS1: the first three isotopes of every eluting precursor
        empty!(acc)
        for i in live, iso in 0:2
            p = precursors[i]
            _synth_add!(acc, p.mz + iso * 1.00336 / p.charge, _synth_count(rng, 2p.abundance * elu[i] * (0.55, 0.3, 0.15)[iso+1]))
        end
        emit!((c - 1) * E + 1, acc, t0)
        # MS2: raw slices x_j, then the moving sums y_q
        for j in 1:nq
            xj = x[j]; empty!(xj)
            for i in live
                p = precursors[i]
                w = max(0.0, 1 - abs(p.mz - centers[j] - trans_offset) / trans_half)
                w > 0 || continue
                lam = p.abundance * elu[i] * w
                _synth_add!(xj, p.mz, _synth_count(rng, precursor_share * lam))
                for (fm, fi) in zip(p.frag_mz, p.frag_int)
                    _synth_add!(xj, fm, _synth_count(rng, lam * fi))
                end
            end
            for _ in 1:noise_ions                    # isolated single ions (what the box measurement counts)
                b = _synth_bin((lo_bin + rand(rng) * (hi_bin - lo_bin))^2)
                xj[b] = get(xj, b, 0) + 1
            end
        end
        for q in 1:nq
            empty!(acc)
            for j in max(1, q - box + 1):q, (b, v) in x[j]
                acc[b] = get(acc, b, 0) + v
            end
            emit!((c - 1) * E + 1 + q, acc, t0 + q * dwell)
        end
    end
    index = ScanIndex(off, sz, ms, rt, tic, bpi, bpb)
    rate = round(Int, step / dwell)
    method = "$(name)_ZTscan_$(rate)Da-sec_$(round(Int, box * step))DaQ1"
    WiffRun("$name.wiff", "$name.wiff.scan", 1, index, windows, [(100.0, 2000.0) for _ in 1:E], method, take!(io),
            NTuple{2,Float64}[], SYNTH_BIN_STEP, "")
end
