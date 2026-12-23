# ©2026 Washington University
#
# This file is part of Pioneer.jl and is licensed under the
# Washington University non-commercial research license.
# See the LICENSE file in the project root for full terms.

# Per-cycle Q1 features for de-summed ZT files searched as DIA (desum_dia.jl).
#
# Within one cycle a precursor is deconvolved in several adjacent, overlapping Q1 slices. The weights are
# transmission-corrected, so for a real precursor the raw signal s_j = w_j * t_j (t_j = transmission of its isotope
# envelope in slice j, from the file's fitted quad model) and each fragment's intensity should both track t_j. A match
# driven by an interferer at another m/z, or by random fragment hits (decoys), gives a shifted, flat or inconsistent
# Q1 profile. Every row of a (precursor, cycle) group gets the group's values.
#
# Profile A (from the PSM rows): the expected slices are every slice of the cycle with t_j >= 0.5 plus any slice
# holding a row; missing rows count as zero.
# Profile S (from the spectra): for each of the precursor's top-8 library fragments, the most intense peak within the
# calibrated fragment tolerance in the slices whose precursor bounds hold the precursor, plus two slices on each side.
#
# Screened on 2/5/10 Da (2026-12): these 8 of 27 candidate features gave the most IDs per second of search.

const DESUM_Q1_A = Symbol[
    :dq1_cosine,           # cosine(s, t) over the expected slices
    :dq1_pcor,             # Pearson(s, t)
    :dq1_centroid_offset,  # signal-weighted Q1 centroid minus the expected centroid (Da)
    :dq1_apex_offset,      # slice of max s minus slice of max t (Q1 steps)
    :dq1_weight_cv,        # CV of the corrected weights over slices with t >= 0.5 and a row (-1 if < 2)
    :dq1_coverage,         # fraction of slices with t >= 0.5 that hold a row
]
const DESUM_Q1_S = Symbol[
    :frag_corr_strength_q1s,      # rank-weighted sum of positive Pearson(fragment profile, t)
    :frag_cosine_mean_q1s,        # rank-weighted mean cosine(fragment profile, t) over fragments with signal
]
const DESUM_Q1_FEATURES = vcat(DESUM_Q1_A, DESUM_Q1_S)
append!(PRESCORE_FEATURES, DESUM_Q1_FEATURES)
append!(ADVANCED_FEATURE_SET, DESUM_Q1_FEATURES)

"Profile S: slices beyond the ones whose precursor bounds hold the precursor, on each side."
const DESUM_Q1S_SLICES_BEYOND = 2

"Half-maximum width (al + ar, Da) of the 2 Da reference shape the feature reaches were tuned on."
const DESUM_REACH_REF_WIDTH = 0.742f0 + 1.790f0

"""
    _desum_reach(qtm) -> (reach_a, reach_c)

Q1 reach of the features in Da: slices whose centre is within `reach_a` of the precursor enter profile A, and
`reach_c` bounds the transmission cache and profile S. Tuned on the 2 Da shape (±3.5 / ±4 Da) and scaled by the
fitted half-maximum width (al + ar) relative to it, so 5 and 10 Da windows get proportionally wider reaches.
"""
function _desum_reach(qtm::RazoQuadModel)
    f = (qtm.params.al + qtm.params.ar) / DESUM_REACH_REF_WIDTH
    (3.5f0 * f, 4f0 * f)
end

# Only de-summed files with a fitted Razo model get the features (a file whose quad tuning fell back to another model
# gets none; precursor scoring then leaves them out for every file).
desum_add_q1_features!(::QuadTransmissionModel, psms, spectra, search_context, ms_file_idx, rank_table) = nothing
desum_add_q1_features!(qtm::RazoQuadModel, psms::DataFrame, spectra::MassSpecData, search_context::SearchContext,
                       ms_file_idx::Integer, rank_table) =
    desum_dia_mode(spectra) ? _desum_add_q1_features!(qtm, psms, spectra, search_context, ms_file_idx) : nothing

function _desum_add_q1_features!(qtm::RazoQuadModel, psms::DataFrame, spectra::MassSpecData,
                                 search_context::SearchContext, ms_file_idx::Integer)
    nrow(psms) == 0 && return nothing
    t0 = time()
    n = nrow(psms)
    precursors = getPrecursors(getSpecLib(search_context))
    iso_splines = getIsoSplines(getSearchData(search_context)[1])

    # scan geometry: centre / width (NaN for MS1), per-cycle contiguous MS2 range with ascending centres
    cmz_raw = getCenterMzs(spectra); iw_raw = getIsolationWidthMzs(spectra)
    ns = length(cmz_raw)
    cmz = Float32[coalesce(cmz_raw[i], NaN32) for i in 1:ns]
    iw  = Float32[coalesce(iw_raw[i], 0f0) for i in 1:ns]
    cyc_s = Vector{Int}(getCycleIdxs(spectra))
    cmin = minimum(cyc_s); ncyc = maximum(cyc_s) - cmin + 1
    cfirst = zeros(Int, ncyc); clast = zeros(Int, ncyc)
    @inbounds for i in 1:ns
        isnan(cmz[i]) && continue
        c = cyc_s[i] - cmin + 1
        cfirst[c] == 0 && (cfirst[c] = i)
        clast[c] = i
    end
    badc = falses(ncyc)
    @inbounds for c in 1:ncyc
        cfirst[c] == 0 && (badc[c] = true; continue)
        for i in (cfirst[c] + 1):clast[c]
            (isnan(cmz[i]) || cmz[i] < cmz[i - 1]) && (badc[c] = true; break)
        end
    end
    nbad = count(badc)

    # rows grouped by (precursor, scan) -> contiguous (precursor, cycle) groups
    pid = convert(Vector{UInt32}, psms[!, :precursor_idx])
    scn = convert(Vector{UInt32}, psms[!, :scan_idx])
    wts = convert(Vector{Float32}, psms[!, :weight])
    # MainSearch hands over the table in (precursor_idx, scan_idx) order; then the groups are contiguous
    in_order = _desum_is_ordered(pid, scn)
    perm = in_order ? (1:n) : sortperm([(UInt64(pid[i]) << 32) | UInt64(scn[i]) for i in 1:n]; alg = QuickSort)
    in_order || @user_warn "De-summed Q1 features: PSM table not in (precursor, scan) order; sorted it"
    gstart, gcyc = _desum_group_starts(perm, pid, scn, cyc_s)
    ng = length(gstart) - 1
    tst, toff = _desum_transmission_cache(perm, gstart, gcyc, pid, cmz, iw, cmin, cfirst, clast, badc,
                                          getMz(precursors), getCharge(precursors), getSulfurCount(precursors),
                                          iso_splines, qtm)

    oa = ntuple(_ -> zeros(Float32, n), length(DESUM_Q1_A))
    os = ntuple(_ -> zeros(Float32, n), length(DESUM_Q1_S))
    _desum_q1_kernel!(oa, perm, gstart, ng, pid, scn, wts, cmz, iw, cyc_s, cmin, cfirst, clast, badc,
                      getMz(precursors), getCharge(precursors), getSulfurCount(precursors), iso_splines, qtm, tst, toff)
    spec_lib = getSpecLib(search_context)
    ion_list = getFragmentLookupTable(spec_lib)
    gord = _stable_counting_order(gcyc, cmin, ncyc)   # groups in cycle order: each task decodes a cycle's scans once
    _desum_q1s_kernel!(os, perm, gstart, gord, gcyc, pid, spectra, cmz, iw, cmin, cfirst, clast, badc,
                       getMz(precursors), getCharge(precursors), getSulfurCount(precursors), iso_splines, qtm,
                       ion_list, getFragments(ion_list), getMassErrorModel(search_context, ms_file_idx), tst, toff)

    for (k, f) in enumerate(DESUM_Q1_A); psms[!, f] = oa[k]; end
    for (k, f) in enumerate(DESUM_Q1_S); psms[!, f] = os[k]; end
    @debug_l1 "De-summed Q1 features: $ng (precursor, cycle) groups from $n PSMs" *
              (nbad > 0 ? " ($nbad cycles without an ordered Q1 sweep skipped)" : "") *
              " in $(round(time() - t0, digits = 1)) s"
    return nothing
end

@inline _put!(v::Vector{Float32}, rows, x::Float32) = (@inbounds for r in rows; v[r] = x; end; nothing)

function _desum_q1_kernel!(o, perm, gstart, ng, pid, scn, wts, cmz, iw, cyc_s, cmin, cfirst, clast,
                           badc, pmz, pz, psul, iso_splines, qtm, tst, toff)
    ra, rc = _desum_reach(qtm)
    nchunk = min(ng, 8 * Threads.nthreads())
    Threads.@threads :dynamic for ch in 1:nchunk
        g_lo = div((ch - 1) * ng, nchunk) + 1
        g_hi = div(ch * ng, nchunk)
        buf = zeros(Float32, 5)
        Et = Float32[]; Ew = Float32[]; Ex = Float32[]; Eh = Bool[]; Es = Float32[]
        rows = Int[]
        @inbounds for g in g_lo:g_hi
            i0 = gstart[g]; i1 = gstart[g + 1] - 1
            empty!(rows); for i in i0:i1; push!(rows, perm[i]); end
            r1 = rows[1]
            p = pid[r1]; c = cyc_s[scn[r1]] - cmin + 1
            badc[c] && continue
            m = pmz[p]; z = pz[p]; su = psul[p]
            cf = cfirst[c]; cl = clast[c]
            vcm = view(cmz, cf:cl)
            lo = searchsortedfirst(vcm, m - ra) + cf - 1
            hi = searchsortedlast(vcm, m + ra) + cf - 1
            lo4 = searchsortedfirst(vcm, m - rc) + cf - 1           # the cache holds the +-rc reach
            tb = tst === nothing ? 0 : toff[g] + 1
            empty!(Et); empty!(Ew); empty!(Ex); empty!(Eh)
            ri = 1                                     # rows are in ascending scan order
            for j in lo:hi
                while ri <= length(rows) && scn[rows[ri]] < j; ri += 1; end
                has = ri <= length(rows) && scn[rows[ri]] == j
                t = _desum_t(tst, tb, j, lo4, iso_splines, qtm, m, z, su, cmz, iw, buf)
                (t >= 0.5f0 || has) || continue
                push!(Et, t); push!(Ex, cmz[j]); push!(Eh, has)
                push!(Ew, has ? wts[rows[ri]] : 0f0)
            end
            L = length(Et)
            L >= 1 || continue
            resize!(Es, L)
            st = 0f0; ss = 0f0; tt = 0f0; S = 0f0; T = 0f0; Sx = 0f0; Tx = 0f0
            js = 1; jt = 1
            for j in 1:L
                s = Ew[j] * Et[j]; Es[j] = s
                st += s * Et[j]; ss += s * s; tt += Et[j] * Et[j]
                S += s; T += Et[j]; Sx += s * Ex[j]; Tx += Et[j] * Ex[j]
                s > Es[js] && (js = j); Et[j] > Et[jt] && (jt = j)
            end
            cosv = (ss > 0f0 && tt > 0f0) ? st / sqrt(ss * tt) : 0f0
            pcv = L >= 3 ? _frag_pcor(Es, Et) : 0f0
            cen = (S > 0f0 && T > 0f0) ? Sx / S - Tx / T : 0f0
            apo = S > 0f0 ? Float32(js - jt) : 0f0
            nh = 0; nhc = 0; mw = 0f0; mw2 = 0f0
            for j in 1:L
                Et[j] >= 0.5f0 || continue
                nh += 1
                if Eh[j]; nhc += 1; mw += Ew[j]; mw2 += Ew[j] * Ew[j]; end
            end
            cv = -1f0
            if nhc >= 2 && mw > 0f0
                mu = mw / nhc; var = max(mw2 / nhc - mu * mu, 0f0)
                cv = sqrt(var) / mu
            end
            cov = nh > 0 ? Float32(nhc / nh) : 0f0
            _put!(o[1], rows, cosv); _put!(o[2], rows, pcv); _put!(o[3], rows, cen)
            _put!(o[4], rows, apo); _put!(o[5], rows, cv); _put!(o[6], rows, cov)
        end
    end
    return nothing
end

# Transmission of precursor (m, z, su) in scan j: from the cache (entry starting at tst[tb] = scan lo4), or computed.
@inline _desum_t(tst::Vector{Float32}, tb::Int, j::Int, lo4::Int, iso_splines, qtm, m, z, su, cmz, iw, buf) =
    @inbounds tst[tb + (j - lo4)]
@inline _desum_t(::Nothing, tb::Int, j::Int, lo4::Int, iso_splines, qtm, m, z, su, cmz, iw, buf) =
    _compute_fraction_transmitted(iso_splines, qtm, m, z, su, cmz[j], iw[j], buf)

"Group order by cycle; identical to `sortperm(gcyc; alg = DEFAULT_STABLE)`, in O(groups)."
function _stable_counting_order(gcyc::Vector{Int}, cmin::Int, ncyc::Int)
    cnt = zeros(Int, ncyc + 1)
    @inbounds for c in gcyc; cnt[c - cmin + 2] += 1; end
    @inbounds for k in 2:(ncyc + 1); cnt[k] += cnt[k - 1]; end
    ord = Vector{Int}(undef, length(gcyc))
    @inbounds for g in eachindex(gcyc)
        k = gcyc[g] - cmin + 1
        cnt[k] += 1; ord[cnt[k]] = g
    end
    return ord
end

"""
Transmission of each precursor over the scans within +-rc Da of it (`_desum_reach`), computed once per (precursor,
cycle grid) instead of once per (precursor, cycle). Cycles with the same scan centres and widths ("grid") give the
same values, and a precursor's groups are consecutive in the table, so an entry is reused across its cycles. Returns
`(tst, toff)`: group g's values start at `tst[toff[g] + 1]` (scan `lo4`); `tst === nothing` (compute directly) when
the cycles have more than 64 distinct grids.
"""
function _desum_transmission_cache(perm, gstart, gcyc, pid, cmz, iw, cmin, cfirst, clast, badc, pmz, pz, psul,
                                   iso_splines, qtm)
    ncyc = length(cfirst)
    _, rc = _desum_reach(qtm)
    tid = zeros(Int32, ncyc)
    grids = Dict{Tuple{Vector{Float32}, Vector{Float32}}, Int32}()
    for c in 1:ncyc
        badc[c] && continue
        key = (cmz[cfirst[c]:clast[c]], iw[cfirst[c]:clast[c]])
        tid[c] = get!(grids, key, Int32(length(grids) + 1))
    end
    length(grids) > 64 && return nothing, Int64[]
    ng = length(gstart) - 1
    toff = Vector{Int64}(undef, ng)
    ent_g = Int[]; ent_off = Int64[]; ent_lo = Int[]; ent_hi = Int[]
    off = Int64(0); prevp = UInt32(0); prevt = Int32(0)
    @inbounds for g in 1:ng
        c = gcyc[g] - cmin + 1
        badc[c] && (toff[g] = -1; continue)
        p = pid[perm[gstart[g]]]; T = tid[c]
        if p != prevp || T != prevt
            cf = cfirst[c]; vcm = view(cmz, cf:clast[c]); m = pmz[p]
            lo4 = searchsortedfirst(vcm, m - rc) + cf - 1
            hi4 = searchsortedlast(vcm, m + rc) + cf - 1
            push!(ent_g, g); push!(ent_off, off); push!(ent_lo, lo4); push!(ent_hi, hi4)
            off += max(hi4 - lo4 + 1, 0); prevp = p; prevt = T
        end
        toff[g] = ent_off[end]
    end
    tst = Vector{Float32}(undef, off)
    ne = length(ent_g)
    nchunk = min(ne, 8 * Threads.nthreads())
    Threads.@threads :dynamic for ch in 1:nchunk
        buf = zeros(Float32, 5)
        @inbounds for e in (div((ch - 1) * ne, nchunk) + 1):div(ch * ne, nchunk)
            p = pid[perm[gstart[ent_g[e]]]]
            m = pmz[p]; z = pz[p]; su = psul[p]
            for j in ent_lo[e]:ent_hi[e]
                tst[ent_off[e] + 1 + (j - ent_lo[e])] =
                    _compute_fraction_transmitted(iso_splines, qtm, m, z, su, cmz[j], iw[j], buf)
            end
        end
    end
    return tst, toff
end

# Function barriers: the caller's columns come out of a DataFrame, so loops over them there are not specialised.
function _desum_is_ordered(pid::Vector{UInt32}, scn::Vector{UInt32})
    @inbounds for i in 2:length(pid)
        (pid[i] < pid[i - 1] || (pid[i] == pid[i - 1] && scn[i] < scn[i - 1])) && return false
    end
    return true
end

"Start row (in `perm` order) of each contiguous (precursor, cycle) group, plus each group's cycle."
function _desum_group_starts(perm, pid::Vector{UInt32}, scn::Vector{UInt32}, cyc_s::Vector{Int})
    n = length(pid)
    gstart = Int[1]
    @inbounds for i in 2:n
        a = perm[i - 1]; b = perm[i]
        (pid[a] != pid[b] || cyc_s[scn[a]] != cyc_s[scn[b]]) && push!(gstart, i)
    end
    push!(gstart, n + 1)
    gcyc = Int[cyc_s[scn[perm[gstart[g]]]] for g in 1:(length(gstart) - 1)]
    return gstart, gcyc
end

# _frag_pcor split in two so each profile is centred once: same mean, same per-element operations, same summation order.
@inline function _desum_center!(d::Vector{Float32}, x::Vector{Float32})
    mx = mean(x); resize!(d, length(x)); sx = 0f0
    @inbounds for j in eachindex(x)
        dx = x[j] - mx; d[j] = dx; sx += dx * dx
    end
    return sx
end
@inline function _desum_pc(dx::Vector{Float32}, sx::Float32, dy::Vector{Float32}, sy::Float32)
    length(dx) < 2 && return 0f0
    sxy = 0f0
    @inbounds for j in eachindex(dx); sxy += dx[j] * dy[j]; end
    d = sqrt(sx * sy)
    d > 0 ? Float32(sxy / d) : 0f0
end

# 1-m/z bucket index of a scan's (ascending) peaks: bi[k] = first peak with mz >= b0 + k - 1. Returns b0.
function _desum_bucket!(bi::Vector{Int32}, mz::Vector{Float32}, n::Int)
    if n == 0
        resize!(bi, 1); bi[1] = 1; return 0
    end
    @inbounds b0 = floor(Int, mz[1]); @inbounds nb = floor(Int, mz[n]) - b0 + 1
    resize!(bi, nb + 1)
    a = 1
    @inbounds for k in 1:(nb + 1)
        thr = Float32(b0 + k - 1)
        while a <= n && mz[a] < thr; a += 1; end
        bi[k] = Int32(a)
    end
    return b0
end

# Most intense peak in [lo, hi]; the bucket gives the same start as searchsortedfirst(mz[1:n], lo).
@inline function _desum_peak_in_b(mz, it, n::Int, bi::Vector{Int32}, b0::Int, lo::Float32, hi::Float32)
    nb = length(bi) - 1
    @inbounds a = Int(bi[clamp(floor(Int, lo) - b0, 0, nb) + 1])
    @inbounds while a <= n && mz[a] < lo; a += 1; end
    best = 0f0
    @inbounds while a <= n && mz[a] <= hi
        it[a] > best && (best = it[a]); a += 1
    end
    return best
end

# Same answer as _desum_peak_in_b with one 8-lane test instead of the walk. Needs 8 sentinel peaks after the scan's
# n peaks (mz = +Inf, intensity 0), so 8 values can always be loaded from the bucket start (<= n+1). If the 8th
# loaded peak is still <= hi the window may continue past the 8 (or lo was not reached): exact scalar path.
@inline function _desum_winmax8(m::_FUSED_F32x8, t::_FUSED_F32x8, lo::_FUSED_F32x8, hi::_FUSED_F32x8)::Float32
    Core.Intrinsics.llvmcall("""
        %ge = fcmp oge <8 x float> %0, %2
        %le = fcmp ole <8 x float> %0, %3
        %in = and <8 x i1> %ge, %le
        %v  = select <8 x i1> %in, <8 x float> %1, <8 x float> zeroinitializer
        %r  = call float @llvm.vector.reduce.fmax.v8f32(<8 x float> %v)
        ret float %r
    """, Float32, Tuple{_FUSED_F32x8, _FUSED_F32x8, _FUSED_F32x8, _FUSED_F32x8}, m, t, lo, hi)
end
@inline function _desum_peak_in_b8(mz::Vector{Float32}, it::Vector{Float32}, n::Int, bi::Vector{Int32}, b0::Int,
                                   lo::Float32, hi::Float32)
    nb = length(bi) - 1
    @inbounds a = Int(bi[clamp(floor(Int, lo) - b0, 0, nb) + 1])
    @inbounds mz[a + 7] <= hi && return _desum_peak_in_b(mz, it, n, bi, b0, lo, hi)
    b = GC.@preserve mz it _desum_winmax8(_fused_vload8(mz, a), _fused_vload8(it, a),
                                          _fused_vbroadcast8(lo), _fused_vbroadcast8(hi))
    return max(b, 0f0)
end

function _desum_q1s_kernel!(o, perm, gstart, gord, gcyc, pid, spectra, cmz, iw, cmin, cfirst, clast, badc,
                            pmz, pz, psul, iso_splines, qtm, ion_list, fragments, mem, tst, toff)
    rank_weights = _fragment_rank_weights(8)
    _, rc = _desum_reach(qtm)
    kbeyond = DESUM_Q1S_SLICES_BEYOND
    ng = length(gord)
    # chunk boundaries on cycle changes so a cycle is never split between tasks
    nchunk = min(ng, 16 * Threads.nthreads())
    bounds = Int[1]
    for ch in 1:(nchunk - 1)
        b = max(div(ch * ng, nchunk) + 1, bounds[end])
        while b <= ng && b > 1 && gcyc[gord[b]] == gcyc[gord[b - 1]]; b += 1; end
        b > bounds[end] && b <= ng && push!(bounds, b)
    end
    push!(bounds, ng + 1)
    Threads.@threads :dynamic for ch in 1:(length(bounds) - 1)
        dbuf = PeakDecodeBuffer()
        cmzs = Vector{Vector{Float32}}(); cint = Vector{Vector{Float32}}(); cnp = Int[]; cdone = Bool[]
        cbi = Vector{Vector{Int32}}(); cb0 = Int[]; flo = zeros(Float32, 8); fhi = zeros(Float32, 8)
        dc = [Float32[] for _ in 1:8]; dcE = Float32[]; sdc = zeros(Float32, 8)
        cur_c = -1; cf = 0; cl = 0
        buf = zeros(Float32, 5)
        Et = Float32[]
        Ef = [Float32[] for _ in 1:8]; fmz = zeros(Float32, 8)
        cfw = zeros(Float32, 8)
        Js = Int[]
        @inbounds for gi in bounds[ch]:(bounds[ch + 1] - 1)
            g = gord[gi]
            r1 = perm[gstart[g]]
            c = gcyc[g] - cmin + 1
            badc[c] && continue
            if c != cur_c                                   # new cycle: reset the scan cache
                cur_c = c; cf = cfirst[c]; cl = clast[c]; L = cl - cf + 1
                while length(cmzs) < L
                    push!(cmzs, Float32[]); push!(cint, Float32[]); push!(cnp, 0); push!(cdone, false)
                    push!(cbi, Int32[]); push!(cb0, 0)
                end
                fill!(view(cdone, 1:L), false)
            end
            p = pid[r1]                                     # all rows of a group share the precursor
            m = pmz[p]; z = pz[p]; su = psul[p]
            vcm = view(cmz, cf:cl)
            lo = searchsortedfirst(vcm, m - rc) + cf - 1
            hi = searchsortedlast(vcm, m + rc) + cf - 1
            # top-8 library fragments by rank (first fragment of each rank)
            fill!(fmz, 0f0)
            for fi in getPrecFragRange(ion_list, p)
                fr = fragments[fi]; rk = Int(getRank(fr))
                (1 <= rk <= 8 && fmz[rk] == 0f0) && (fmz[rk] = Float32(getMz(fr)))
            end
            for k in 1:8                                    # tolerance windows, once per group
                fmz[k] > 0f0 && ((flo[k], fhi[k]) = getMzBounds(mem, fmz[k]))
            end
            empty!(Et); for k in 1:8; empty!(Ef[k]); end
            # slices whose inclusion bounds hold the precursor (isotope error (1,0): M0 up to one C13 spacing below
            # the low bound), plus `kbeyond` slices on each side whatever their transmission; clipped to the reach
            empty!(Js)
            tb = tst === nothing ? 0 : toff[g] + 1
            jin_lo = 0; jin_hi = -1; dz = 1.00336f0 / Float32(z)
            for j in lo:hi
                blo, bhi = getQuadTransmissionBounds(qtm, cmz[j], iw[j])
                if m >= blo - dz && m <= bhi
                    jin_lo == 0 && (jin_lo = j); jin_hi = j
                end
            end
            if jin_lo > 0
                for j in max(lo, jin_lo - kbeyond):min(hi, jin_hi + kbeyond)
                    t = _desum_t(tst, tb, j, lo, iso_splines, qtm, m, z, su, cmz, iw, buf)
                    push!(Js, j); push!(Et, t)
                end
            end
            # decode the scans this cycle has not decoded yet
            for j in Js
                sj = j - cf + 1
                if !cdone[sj]
                    mzv, itv = getPeaks!(dbuf, spectra, j)
                    np = length(mzv)
                    resize!(cmzs[sj], np + 8); resize!(cint[sj], np + 8)
                    copyto!(cmzs[sj], 1, mzv, 1, np); copyto!(cint[sj], 1, itv, 1, np); cnp[sj] = np; cdone[sj] = true
                    @inbounds for i in (np + 1):(np + 8); cmzs[sj][i] = Inf32; cint[sj][i] = 0f0; end
                    cb0[sj] = _desum_bucket!(cbi[sj], cmzs[sj], np)
                end
            end
            # fragment peak lookups
            for j in Js
                sj = j - cf + 1
                for k in 1:8
                    v = 0f0
                    fmz[k] > 0f0 && (v = _desum_peak_in_b8(cmzs[sj], cint[sj], cnp[sj], cbi[sj], cb0[sj], flo[k], fhi[k]))
                    push!(Ef[k], v)
                end
            end
            L = length(Et)
            rows = view(perm, gstart[g]:(gstart[g + 1] - 1))
            L >= 3 || continue
            cosm = 0f0; wsum = 0f0
            tt = 0f0; for j in 1:L; tt += Et[j] * Et[j]; end
            k_first_sig = true; sE = 0f0
            for k in 1:8
                fp = Ef[k]
                mx = 0f0; ff = 0f0; ft = 0f0
                for j in 1:L
                    fp[j] > mx && (mx = fp[j]); ff += fp[j] * fp[j]; ft += fp[j] * Et[j]
                end
                if mx > 0f0
                    k_first_sig && (sE = _desum_center!(dcE, Et); k_first_sig = false)
                    sdc[k] = _desum_center!(dc[k], fp)
                    cfw[k] = _desum_pc(dc[k], sdc[k], dcE, sE)      # == _frag_pcor(fp, Et), bit for bit
                    cosm += rank_weights[k] * ft / sqrt(ff * tt); wsum += rank_weights[k]
                else
                    cfw[k] = 0f0
                end
            end
            str, _ = _positive_corr_summary(cfw, rank_weights)
            cosm = wsum > 0f0 ? cosm / wsum : 0f0
            _put!(o[1], rows, str); _put!(o[2], rows, cosm)
        end
    end
    return nothing
end
