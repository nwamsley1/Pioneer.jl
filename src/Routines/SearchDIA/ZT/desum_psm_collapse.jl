# ©2026 Washington University
#
# This file is part of Pioneer.jl and is licensed under the
# Washington University non-commercial research license.
# See the LICENSE file in the project root for full terms.

# One PSM per (precursor, cycle) on de-summed ZT files searched as DIA (desum_dia.jl).
#
# A de-summed file stores each (halved) Q1 slice as its own overlapping DIA window, so a precursor is scored in
# several slices of one cycle, each with a fraction of the ions of a ZT running-sum spectrum. The rows of each
# (precursor, cycle) are collapsed to one: the ANCHOR row (the slice
# transmitting the precursor best, ties -> higher weight) is kept, and over all the group's rows (t = fraction of the
# precursor's isotope envelope transmitted in that slice):
#   frag1-8_int                       sum over slices (the summed spectrum's fragment intensities)
#   weight                            sum(t w) / sum(t)
#   fitted/shadow_frag1-8_int         sum(t x) (transmission-weighted spectra)
#   spectral scores (DESUM_PSM_MEAN_SCORES)  t-weighted means
#   ion counts (DESUM_PSM_MAX_COUNTS)        maximum over the slices
# The per-slice spectral scores come from each slice's whole design matrix, which the table does not keep, so they
# cannot be recomputed on the summed spectrum; their t-weighted mean is the closest the table allows.
#
# On a collapsed file the anchor slice changes between cycles, so MainSearch groups a precursor's rows by precursor
# only (chromatogram, best-per-precursor and trace features), as one window (`desum_psm_windows`).
#
# A file Main Search deconvolves in rounds (`chunked_main_deconvolution`) gets the Q1 features and the collapse per
# round (`desum_round_collapse!`): both read only one (precursor, cycle) group plus that cycle's spectra, so the result
# is the same as on the joined table, and the full per-slice table is never held. A round is not whole cycles (each
# thread's scans are cut into rounds at its own points), so rows of cycles that still have unsearched scans are
# carried into the next round; the last round processes everything left.

const DESUM_PSM_MEAN_SCORES = Symbol[:gof, :fitted_hellinger, :fitted_manhattan_distance, :poisson,
                                     :max_matched_residual, :max_unmatched_residual,
                                     :log2_intensity_explained, :error, :log_by_ratio_m0]
const DESUM_PSM_MAX_COUNTS = Symbol[:y_count, :longest_y, :total_ions]

"Whether this file's PSMs are collapsed to one per (precursor, cycle): every de-summed ZT file."
desum_psm_collapse_on(spectra::MassSpecData) = desum_dia_mode(spectra)

"""
    desum_psm_windows(spectra, center_mzs, isolation_widths) -> (center_mzs, isolation_widths)

The scan windows MainSearch groups a precursor's rows by: on a collapsed file one constant window for every scan,
otherwise the file's own.
"""
desum_psm_windows(spectra::MassSpecData, center_mzs, isolation_widths) =
    desum_psm_collapse_on(spectra) ?
        (zeros(Float32, length(center_mzs)), zeros(Float32, length(isolation_widths))) :
        (center_mzs, isolation_widths)

"""
    desum_psm_collapse(psms, spectra, search_context, ms_file_idx) -> DataFrame

The collapsed table (one row per (precursor, cycle), in (precursor, scan) order), or `psms` unchanged when the
collapse is off for this file. The input table's columns are reused (shrunk in place); callers replace the table
with the returned one.
"""
function desum_psm_collapse(psms::DataFrame, spectra::MassSpecData, search_context::SearchContext,
                            ms_file_idx::Integer)
    (desum_psm_collapse_on(spectra) && nrow(psms) > 0) || return psms
    n = nrow(psms)
    precursors = getPrecursors(getSpecLib(search_context))
    iso_splines = getIsoSplines(getSearchData(search_context)[1])
    qtm = getQuadTransmissionModel(search_context, ms_file_idx)

    cmz_raw = getCenterMzs(spectra); iw_raw = getIsolationWidthMzs(spectra)
    ns = length(cmz_raw)
    cmz = Float32[coalesce(cmz_raw[i], 0f0) for i in 1:ns]
    iw  = Float32[coalesce(iw_raw[i], 0f0) for i in 1:ns]
    cyc_s = Vector{Int}(getCycleIdxs(spectra))

    # The collapse runs in place on a table in (precursor, scan) order whose columns are distinct plain Vectors of a
    # bits type (what MainSearch hands over); anything else is first brought into that form.
    if !_desum_is_ordered(convert(Vector{UInt32}, psms[!, :precursor_idx]), convert(Vector{UInt32}, psms[!, :scan_idx]))
        psms = psms[sortperm(collect(zip(psms[!, :precursor_idx], psms[!, :scan_idx]))), :]
    end
    if !_desum_inplace_ok(psms)
        psms = DataFrame([collect(c) for c in eachcol(psms)], propertynames(psms); copycols = false)
        _desum_inplace_ok(psms) || error("desum PSM collapse: a column is not a plain vector of a bits type")
    end
    pid = convert(Vector{UInt32}, psms[!, :precursor_idx])
    scn = convert(Vector{UInt32}, psms[!, :scan_idx])
    gstart, _ = _desum_group_starts(1:n, pid, scn, cyc_s)
    ng = length(gstart) - 1

    # transmission of each row's precursor in its slice
    t = _desum_row_transmission(pid, scn, cmz, iw, getMz(precursors), getCharge(precursors),
                                getSulfurCount(precursors), iso_splines, qtm)
    sizes = zeros(Int, 6)
    out = _desum_collapse_inplace!(psms, gstart, t, sizes)
    @debug_l1 "De-summed PSM collapse: $n PSMs -> $ng (precursor, cycle) PSMs; groups with 1/2/3/4/5/6+ rows: " *
              join(sizes, "/")
    return out
end

"Whether the collapse can run in place: every column its own plain Vector of a bits type."
_desum_inplace_ok(psms::DataFrame) =
    all(c -> c isa Vector && isbitstype(eltype(c)), eachcol(psms)) && allunique(objectid(c) for c in eachcol(psms))

#==========================================================================================================
Per-round collapse (see top of file)
==========================================================================================================#

"Whether Main Search runs the de-summed Q1 features and the PSM collapse per round (see top of file)."
desum_round_collapse_on(spectra::MassSpecData) = desum_psm_collapse_on(spectra)

mutable struct DesumRoundState
    cyc::Vector{Int}                       # cycle index of every scan
    cmin::Int
    remaining::Vector{Int}                 # per cycle: scans not yet deconvolved
    carry::Union{Nothing, DataFrame}       # rows of cycles still incomplete
    t::Float64                             # seconds spent here
    n_in::Int; n_out::Int
end

function DesumRoundState(spectra::MassSpecData, rounds)
    cyc = Vector{Int}(getCycleIdxs(spectra))
    cmin = minimum(cyc); remaining = zeros(Int, maximum(cyc) - cmin + 1)
    for tasks in rounds, (_, scans) in tasks, s in scans
        remaining[cyc[s] - cmin + 1] += 1
    end
    return DesumRoundState(cyc, cmin, remaining, nothing, 0.0, 0, 0)
end

"""
    desum_round_collapse!(st, raw, tasks, is_last, spectra, search_context, ms_file_idx, workspace) -> DataFrame

`raw`: one round's rows (per-scan features done, sorted by (precursor_idx, scan_idx)); `tasks`: the round's scans.
Returns the collapsed, featured rows of every cycle now complete (all of them when `is_last`), sorted by
(precursor_idx, scan_idx); the rest wait in `st.carry`.
"""
function desum_round_collapse!(st::DesumRoundState, raw::DataFrame, tasks, is_last::Bool, spectra::MassSpecData,
                               search_context::SearchContext, ms_file_idx::Int64, workspace)
    t0 = time()
    for (_, scans) in tasks, s in scans
        st.remaining[st.cyc[s] - st.cmin + 1] -= 1
    end
    if st.carry !== nothing && nrow(st.carry) > 0
        if nrow(raw) == 0
            raw = st.carry                                      # already in (precursor_idx, scan_idx) order
        else
            # both parts are in (precursor_idx, scan_idx) order with unique keys, so a two-way merge gives the rows
            # exactly as vcat + sort does; anything else falls back to vcat + sort
            m = _desum_merge_sorted(st.carry, raw)
            if m === nothing
                raw = vcat(st.carry, raw)
                permute_psms_by_precursor_idx!(raw, workspace)  # sorts by (precursor_idx, scan_idx)
            else
                raw = m
            end
        end
    end
    st.carry = nothing
    if nrow(raw) == 0
        st.t += time() - t0
        return raw
    end
    if !is_last
        ready = _desum_ready(raw[!, :scan_idx], st.remaining, st.cyc, st.cmin)
        if !all(ready)
            st.carry = raw[.!ready, :]
            raw = raw[ready, :]       # a copy: keepat! would keep the full capacity of every held round
        end
    end
    st.n_in += nrow(raw)
    if nrow(raw) > 0
        desum_add_q1_features!(getQuadTransmissionModel(search_context, ms_file_idx), raw, spectra,
                               search_context, ms_file_idx, getBitVecExcessRanks(search_context, ms_file_idx))
        raw = desum_psm_collapse(raw, spectra, search_context, ms_file_idx)
    end
    st.n_out += nrow(raw)
    st.t += time() - t0
    return raw
end

"""
    _desum_merge_sorted(a, b) -> DataFrame or nothing

Rows of `a` and `b` (same columns and column types, each strictly increasing in (precursor_idx, scan_idx)) merged
into one table in that order: the same table as `vcat(a, b)` sorted by the key. Returns `nothing` (caller falls
back to vcat + sort) if the columns differ, a column is not a `Vector`, or a key repeats or is out of order.
"""
function _desum_merge_sorted(a::DataFrame, b::DataFrame)
    names(a) == names(b) || return nothing
    for (ca, cb) in zip(eachcol(a), eachcol(b))
        (ca isa Vector && cb isa Vector && eltype(ca) === eltype(cb)) || return nothing
    end
    src = _desum_merge_src(a[!, :precursor_idx], a[!, :scan_idx], b[!, :precursor_idx], b[!, :scan_idx])
    src === nothing && return nothing
    cols = Vector{Any}(undef, ncol(a))
    Threads.@threads for c in 1:ncol(a)
        cols[c] = _desum_merge_col(a[!, c], b[!, c], src)
    end
    return DataFrame(cols, names(a); copycols = false)
end
# function barriers so the row loops compile for the concrete column types
function _desum_ready(scn::AbstractVector, remaining::Vector{Int}, cyc::Vector{Int}, cmin::Int)
    ready = BitVector(undef, length(scn))
    @inbounds for i in eachindex(scn)
        ready[i] = remaining[cyc[scn[i]] - cmin + 1] == 0
    end
    return ready
end
function _desum_merge_src(ap::AbstractVector, as::AbstractVector, bp::AbstractVector, bs::AbstractVector)
    na = length(ap); nb = length(bp); n = na + nb
    key(p, s) = (UInt64(p) << 32) | UInt64(s)
    src = Vector{Int}(undef, n)                         # > 0: row of a, < 0: row of b
    i = 1; j = 1; prev = UInt64(0); first = true
    @inbounds for k in 1:n
        if j > nb || (i <= na && key(ap[i], as[i]) < key(bp[j], bs[j]))
            x = key(ap[i], as[i]); src[k] = i; i += 1
        else
            x = key(bp[j], bs[j]); src[k] = -j; j += 1
        end
        (first || x > prev) || return nothing           # repeated or unsorted key
        prev = x; first = false
    end
    return src
end
function _desum_merge_col(ca::Vector{T}, cb::Vector{T}, src::Vector{Int}) where {T}
    v = Vector{T}(undef, length(src))
    @inbounds for k in eachindex(src)
        s = src[k]; v[k] = s > 0 ? ca[s] : cb[-s]
    end
    return v
end

#==========================================================================================================
The collapse in place. The table is in (precursor, scan) order, so group g's rows are gstart[g]:gstart[g+1]-1 with
gstart[g] >= g: writing group g's value to row g of a column never overwrites a row a later group still reads. Each
column is processed on its own (one task per column, groups in increasing order), its values written into its own
first ng rows, and the column is then shrunk to ng. No full-length copy is made. Columns the scores read (fitted /
shadow intensities) are processed after every other column.
==========================================================================================================#

# one value in the column's type (Float16 clamped, integers rounded)
@inline _desum_val(::Type{Float32}, x::Float32) = x
@inline _desum_val(::Type{T}, x::Float32) where {T <: AbstractFloat} = (fm = Float32(floatmax(T)); T(clamp(x, -fm, fm)))
@inline _desum_val(::Type{T}, x::Float32) where {T <: Integer} =
    T(round(clamp(x, Float32(typemin(T)), Float32(typemax(T)))))

# anchor (highest transmission, then weight), per-group transmission sum T and collapsed weight
function _desum_anchor_pass!(anc::Vector{Int}, Tg::Vector{Float32}, wout::Vector{Float32}, sizes::Vector{Int},
                             gstart::Vector{Int}, t::Vector{Float32}, wts::Vector{W}) where {W}
    ng = length(gstart) - 1
    nchunk = max(1, min(ng, 8 * Threads.nthreads()))
    lk = ReentrantLock()
    Threads.@threads :dynamic for ch in 1:nchunk
        sz = zeros(Int, 6)
        @inbounds for g in (div((ch - 1) * ng, nchunk) + 1):div(ch * ng, nchunk)
            i0 = gstart[g]; i1 = gstart[g + 1] - 1
            sz[min(i1 - i0 + 1, 6)] += 1
            best = i0; T = 0f0; TW = 0f0; W_ = 0f0
            for r in i0:i1
                tr = t[r]; wr = Float32(wts[r])
                (tr > t[best] || (tr == t[best] && wr > Float32(wts[best]))) && (best = r)
                T += tr; TW += tr * wr; W_ += wr
            end
            anc[g] = best; Tg[g] = T
            wout[g] = T > 0f0 ? TW / T : W_ / (i1 - i0 + 1)
        end
        lock(lk) do
            sizes .+= sz
        end
    end
    return nothing
end

# op codes: 0 copy the anchor row, 1 collapsed weight, 2 sum, 3 transmission-weighted sum, 4 max, 5 t-weighted mean
function _desum_inplace_col!(col::Vector{E}, op::Int, gstart::Vector{Int}, anc::Vector{Int}, Tg::Vector{Float32},
                             wout::Vector{Float32}, t::Vector{Float32}) where {E}
    ng = length(gstart) - 1
    @inbounds if op == 0
        for g in 1:ng; col[g] = col[anc[g]]; end
    elseif op == 1
        for g in 1:ng; col[g] = _desum_val(E, wout[g]); end
    elseif op == 2
        for g in 1:ng
            s = 0f0
            for r in gstart[g]:(gstart[g + 1] - 1); s += Float32(col[r]); end
            col[g] = _desum_val(E, s)
        end
    elseif op == 3
        for g in 1:ng
            s = 0f0
            for r in gstart[g]:(gstart[g + 1] - 1); s += t[r] * Float32(col[r]); end
            col[g] = _desum_val(E, s)
        end
    elseif op == 4
        for g in 1:ng
            i0 = gstart[g]; mx = Float32(col[i0])
            for r in i0:(gstart[g + 1] - 1); v = Float32(col[r]); v > mx && (mx = v); end
            col[g] = _desum_val(E, mx)
        end
    else
        for g in 1:ng
            i0 = gstart[g]; i1 = gstart[g + 1] - 1; m = i1 - i0 + 1; T = Tg[g]
            a = 0f0; b = 0f0
            for r in i0:i1; x = Float32(col[r]); a += t[r] * x; b += x; end
            col[g] = _desum_val(E, T > 0f0 ? a / T : b / m)
        end
    end
    return nothing
end

function _desum_collapse_inplace!(psms::DataFrame, gstart::Vector{Int}, t::Vector{Float32}, sizes::Vector{Int})
    ng = length(gstart) - 1
    nms = propertynames(psms)
    all(k -> hasproperty(psms, Symbol("frag$(k)_int")), 1:8) || error("desum PSM collapse: frag1-8_int missing")
    anc = Vector{Int}(undef, ng); Tg = Vector{Float32}(undef, ng); wout = Vector{Float32}(undef, ng)
    _desum_anchor_pass!(anc, Tg, wout, sizes, gstart, t, psms[!, :weight])

    have_fs = all(k -> hasproperty(psms, Symbol("fitted_frag$(k)_int")) &&
                       hasproperty(psms, Symbol("shadow_frag$(k)_int")), 1:8)
    op = Dict{Symbol, Int}(:weight => 1)
    for k in 1:8
        op[Symbol("frag$(k)_int")] = 2
        have_fs && (op[Symbol("fitted_frag$(k)_int")] = 3; op[Symbol("shadow_frag$(k)_int")] = 3)
    end
    for c in DESUM_PSM_MEAN_SCORES; hasproperty(psms, c) && (op[c] = 5); end
    for c in DESUM_PSM_MAX_COUNTS;  hasproperty(psms, c) && (op[c] = 4); end
    Threads.@threads :dynamic for c in nms
        _desum_inplace_col!(psms[!, c], get(op, c, 0), gstart, anc, Tg, wout, t)
    end
    cols = AbstractVector[resize!(psms[!, c], ng) for c in nms]
    return DataFrame(cols, nms; copycols = false)
end

function _desum_row_transmission(pid::Vector{UInt32}, scn::Vector{UInt32}, cmz::Vector{Float32},
                                 iw::Vector{Float32}, pmz, pz, psul, iso_splines, qtm)
    n = length(pid)
    t = Vector{Float32}(undef, n)
    nchunk = max(1, min(n, 8 * Threads.nthreads()))
    Threads.@threads :dynamic for ch in 1:nchunk
        buf = zeros(Float32, 5)
        @inbounds for r in (div((ch - 1) * n, nchunk) + 1):div(ch * n, nchunk)
            p = pid[r]; s = scn[r]
            t[r] = _compute_fraction_transmitted(iso_splines, qtm, Float32(pmz[p]), UInt8(pz[p]), UInt8(psul[p]),
                                                 cmz[s], iw[s], buf)
        end
    end
    return t
end
