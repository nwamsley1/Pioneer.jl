# ©2026 Washington University
#
# This file is part of Pioneer.jl and is licensed under the
# Washington University non-commercial research license.
# See the LICENSE file in the project root for full terms.

# ZT Scan DIA de-summing: remove the vendor's moving sum along Q1 from ZT Scan DIA MS2 spectra.
#
# A ZT Scan MS2 spectrum y_q (Q1 step q of one sweep) holds every ion of the raw Q1 slices q-box+1 .. q:
#     y_q = x_q + x_{q-1} + ... + x_{q-box+1}
# so y_q - y_{q-1} = x_q - x_{q-box}, and the raw slices are recovered exactly, step by step up the sweep:
#     x_q = y_q - y_{q-1} + x_{q-box}        (x_q = 0, y_q = 0 for q < 1)
# The arithmetic is done on the raw integer TOF bins and raw intensities of the `.wiff.scan`, before centroiding,
# so equal bins are exactly equal. Idea and checks follow alpharaw's `sciex_ztscan/client/desum_writer.py`
# (timheymann/alpharaw, branch sciex-ztscan-reader), which does the same on spectra from SCIEX's data server.
#
# Two properties of the file are measured before anything is converted, and conversion stops if either fails:
#   quantum  every raw intensity is a whole multiple of one value (the intensity of one ion)
#   box      an isolated single ion appears in exactly `box` consecutive Q1 steps (one length clearly dominates)
# Without them the subtraction would not be exact and would leave negative or fractional "ions". The de-summed slices
# are then checked for exactly that (check_desum).

using Printf

"A sparse spectrum: sorted raw TOF bins and integer intensities."
mutable struct SparseSpec
    n::Int
    bin::Vector{UInt32}
    val::Vector{Int64}
end
SparseSpec() = SparseSpec(0, UInt32[], Int64[])

"Make `v` hold at least `n` elements, doubling: a reused buffer reallocates only a few times per run."
@inline _grow!(v::Vector, n::Integer) = (length(v) < n && resize!(v, max(n, 2 * length(v))); v)
@inline _grow!(s::SparseSpec, n::Integer) = (_grow!(s.bin, n); _grow!(s.val, n); s)

function _set!(s::SparseSpec, buf::ScanBuffer)
    _grow!(s, buf.n)
    m = 0
    @inbounds for k in 1:buf.n
        b = buf.bin[k]; v = Int64(buf.intensity[k])
        if m > 0 && s.bin[m] == b
            s.val[m] += v                     # repeated bin within a block: add
        else
            m += 1; s.bin[m] = b; s.val[m] = v
        end
    end
    issorted(view(s.bin, 1:m)) || throw(ScanFormatError("decoded bins are not ascending"))
    s.n = m
    s
end

"""
    merge3!(out, a, sa, b, sb, c, sc, clip = Val(false)) -> out

out = sa·a + sb·b + sc·c over the union of bins (one linear pass over three sorted spectra), zeros dropped.
Negative results are kept (the caller counts them). With `Val(true)` negative input values are read as 0 (the
clipped de-summed slices, without changing the stored slices the recurrence still needs).
"""
function merge3!(out::SparseSpec, a::SparseSpec, sa::Int, b::SparseSpec, sb::Int, c::SparseSpec, sc::Int,
                 ::Val{clip} = Val(false)) where {clip}
    rd(v) = clip ? max(v, zero(v)) : v
    i = j = l = 1; m = 0; big = typemax(UInt32)
    @inbounds while i <= a.n || j <= b.n || l <= c.n
        ka = i <= a.n ? a.bin[i] : big; kb = j <= b.n ? b.bin[j] : big; kc = l <= c.n ? c.bin[l] : big
        k = min(ka, kb, kc); s = 0
        ka == k && (s += sa * rd(a.val[i]); i += 1)
        kb == k && (s += sb * rd(b.val[j]); j += 1)
        kc == k && (s += sc * rd(c.val[l]); l += 1)
        if s != 0
            m += 1
            m > length(out.bin) && _grow!(out, m)      # grown as it fills (doubling), not to a.n + b.n + c.n
            out.bin[m] = k; out.val[m] = s
        end
    end
    out.n = m
    out
end

const _EMPTY_SPEC = SparseSpec()

"""
    desum_sweep!(x, y, box) -> (n_negative, sum_negative)

De-sum one sweep. `y[q]` are the summed MS2 spectra in ascending Q1 order; `x[q]` receives the raw slices.
Negative values (possible where the vendor's per-bin count ceiling clipped a sum) are counted, then set to 0.
"""
function desum_sweep!(x::AbstractVector{SparseSpec}, y::AbstractVector{SparseSpec}, box::Int)
    nneg = 0; sneg = 0
    for q in eachindex(y)
        prev = q > 1 ? y[q-1] : _EMPTY_SPEC
        back = q > box ? x[q-box] : _EMPTY_SPEC
        merge3!(x[q], y[q], 1, prev, -1, back, 1)
        xq = x[q]
        @inbounds for k in 1:xq.n
            if xq.val[k] < 0
                nneg += 1; sneg -= xq.val[k]
            end
        end
    end
    # negatives stay in x while the sweep is inverted (exact inverse, as alpharaw does) and are clipped only now
    for xq in x, k in 1:xq.n
        @inbounds xq.val[k] < 0 && (xq.val[k] = 0)
    end
    nneg, sneg
end

const DESUM_MAX_SWEEP_NEGATIVE = 0.001  # negative share of a sweep's signal above which the sweep failed
const DESUM_MAX_FAILED_SWEEPS = 0.01    # share of failed sweeps above which the conversion stops
const DESUM_MAX_REPEAT = 0.25           # share of points repeated one box back above which the box is wrong
const DESUM_REPEAT_EVERY = 10           # sweeps between two repeat checks
const DESUM_REPEAT_MIN_POINTS = 1000    # fewer compared points: too little data to judge the repeats

"What one worker saw while de-summing, for `check_desum`."
mutable struct DesumCheck
    nsweeps::Int; nneg::Int; sneg::Int; spos::Int   # sweeps with signal; negative values, their sum; positive sum
    bad::Vector{Int}                                # cycles whose negative share is above DESUM_MAX_SWEEP_NEGATIVE
    nrepeat::Int; ncompared::Int                    # points of x_q found exactly in x_{q-box}, of those compared
end
DesumCheck() = DesumCheck(0, 0, 0, 0, Int[], 0, 0)

function add_sweep!(k::DesumCheck, c::Int, nneg::Int, sneg::Int, spos::Int)
    sneg + spos > 0 || return k
    k.nsweeps += 1; k.nneg += nneg; k.sneg += sneg; k.spos += spos
    sneg > DESUM_MAX_SWEEP_NEGATIVE * (sneg + spos) && push!(k.bad, c)
    k
end

"""
    check_desum(checks) -> (error, bad, nsweeps, nneg, negative_share, repeat_share)

Whether the de-summed slices are right. Summing them again proves nothing: the recurrence gives back y_q for ANY box
and any input. Two things do show an error:

- negative signal. Ion counts cannot be negative, so x_q < 0 means the sweep is not a moving sum of `box` steps: the
  box is wrong, or a record is missing or damaged (which spoils the rest of that sweep). Checked on every sweep.
- ions repeated one box back. A box that divides the true one (2 or 3 for 6) gives no negatives, but leaves every ion
  in x_q and again in x_{q+box}. Checked on every `DESUM_REPEAT_EVERY`-th sweep: 5 and 10 Da
  runs have 5-7 % such repeats (chance) with the right box; a 5 Da run has 43 % or more with a divisor.

`bad` lists the cycles that failed; `error` is a message when the run as a whole did, else `nothing`.
"""
function check_desum(checks::AbstractVector{DesumCheck})
    tot(f) = sum(getfield(k, f) for k in checks; init = 0)
    bad = sort!(reduce(vcat, (k.bad for k in checks); init = Int[])); n = tot(:nsweeps)
    neg = tot(:sneg) / max(tot(:sneg) + tot(:spos), 1); rep = tot(:nrepeat) / max(tot(:ncompared), 1)
    err = if length(bad) > DESUM_MAX_FAILED_SWEEPS * n
        @sprintf("ZT de-summing failed: %d of %d sweeps gave negative ion counts (%.1f %% of all signal). MS2 records are missing or damaged, or the spectra are not the moving sum that was measured", length(bad), n, 100neg)
    elseif tot(:ncompared) >= DESUM_REPEAT_MIN_POINTS && rep > DESUM_MAX_REPEAT
        @sprintf("ZT de-summing failed: %.0f %% of the de-summed points repeat one box further on, so the measured box is too short", 100rep)
    end
    (error = err, bad = bad, nsweeps = n, nneg = tot(:nneg), negative_share = neg, repeat_share = rep)
end

"""
    measure_quantum(values) -> Int

The intensity of one ion: the smallest positive raw intensity, accepted only if at least 99.9 % of all values are
whole multiples of it. Throws otherwise (the file is not ion-counting data, or the intensities were rescaled).
"""
function measure_quantum(values::AbstractVector{<:Integer})
    v = all(>(0), values) ? values : filter(>(0), values)    # (no copy when there is nothing to drop)
    isempty(v) && throw(ArgumentError("ZT de-summing: no positive intensities to measure the ion quantum"))
    q = minimum(v)
    share = count(x -> x % q == 0, v) / length(v)
    share >= 0.999 || throw(ArgumentError(
        "ZT de-summing: intensities are not whole multiples of one ion (smallest value $q; only " *
        "$(round(100share, digits = 2)) % are multiples of it). Not de-summable; convert without de-summing."))
    Int(q)
end

"""
    method_scan_rate(method_name) -> Float64 | nothing

The Q1 scan rate (Da/s) written in a ZT Scan method name, e.g. `..._500Da-sec_...` -> 500.
"""
function method_scan_rate(method_name::AbstractString)
    m = match(r"(\d+(?:\.\d+)?)\s*Da[-_ ]?(?:sec|s)(?![a-z])"i, method_name)
    m === nothing ? nothing : parse(Float64, m.captures[1])
end

"""
    measure_ion_scale(values, method_name) -> (q, Q, rate)

The intensity of one ion. Some firmware stores whole multiples of an integer quantum: then q = Q = that quantum.
Other ZT Scan firmware stores round(n * q) with a NON-integer q: every value is the rounded count times
q = Q * R / R', Q a whole-number nominal quantum, R the method's Q1 scan rate in Da/s, and R' a whole-number rate
within 2 % of R (e.g. R = 498, R' = 500, Q = 100 gives q = 99.6). The ion count n = round(v / q) is then exact (the
rounding error < 0.5 is far below q / 2).

For a non-integer q this fits q from the values and accepts it only if (a) >= 99.9 % of values equal round(n q)
(within 0.5), (b) max |v / q - n| < 0.1, (c) q agrees within 1e-4 with Q R/R' for a whole-number R' within 2 % of
the scan rate R in the method name, and (d) the exact Q R/R' maps >= 99.99 % of values to whole counts (a strong
guard that the file really is rescaled ion counts). Throws otherwise.
"""
function measure_ion_scale(values::AbstractVector{<:Integer}, method_name::AbstractString)
    v = all(>(0), values) ? values : filter(>(0), values)    # (no copy when there is nothing to drop)
    isempty(v) && throw(ArgumentError("ZT de-summing: no positive intensities to measure the ion quantum"))
    m = minimum(v)
    count(x -> x % m == 0, v) / length(v) >= 0.999 && return (Float64(m), Int(m), method_scan_rate(method_name))
    # non-integer quantum: first estimate from mid-size values, where round(v / m) is still the right count
    # (true q within 0.2 % of m: counts up to ~250 round correctly), then refine on large counts
    inmid(x) = 20m <= x <= 200m
    mid = Vector{eltype(v)}(undef, count(inmid, v)); k = 0     # filter, at its exact size
    for x in v; inmid(x) && (mid[k += 1] = x); end
    length(mid) >= 1000 || throw(ArgumentError("ZT de-summing: too few values to fit a non-integer ion quantum"))
    q0 = sum(Float64, mid) / sum(x -> round(x / m), mid)
    q = _refine_quantum(v, q0)       # a separate function: q is reassigned, and closures below would box it
    Q = round(Int, q)
    on = count(x -> abs(x - round(x / q) * q) <= 0.5 + 1e-6, v) / length(v)
    dev = maximum(x -> abs(x / q - round(x / q)), v)
    R = method_scan_rate(method_name)
    Ra = R === nothing ? NaN : round(Q * R / q)          # whole-number rate R' the counts were rescaled to
    pred = R === nothing ? NaN : Q * R / Ra
    msg = @sprintf("ion quantum %.5f (nominal %d): %.4f %% of values = round(n q), max |v/q - n| %.4f; scan-rate prediction %s",
                   q, Q, 100on, dev, R === nothing ? "unavailable (no Da-sec rate in method name \"$method_name\")" :
                   @sprintf("%d x %g/%g = %.5f", Q, R, Ra, pred))
    (on >= 0.999 && dev < 0.1) || throw(ArgumentError("ZT de-summing: intensities are not whole or rescaled ion counts ($msg). " *
                                                      "Not de-summable; convert without de-summing."))
    (R !== nothing && abs(Ra - R) <= 0.02 * R && abs(q - pred) <= 1e-4 * q) || throw(ArgumentError("ZT de-summing: non-integer ion quantum " *
        "does not match the method's scan rate ($msg). Not de-summable; convert without de-summing."))
    # use the exact predicted value: the fit is within ~1e-6, but only the exact q (e.g. 5090/51) maps 100 % of
    # values, and a tiny error in q would miscount very large summed counts (n * dq > 0.5)
    exact = count(x -> abs(x - round(x / pred) * pred) <= 0.5 + 1e-9, v) / length(v)
    exact >= 0.9999 || throw(ArgumentError("ZT de-summing: the scan-rate ion quantum $(pred) maps only " *
        "$(round(100exact, digits = 4)) % of values to whole counts ($msg). Not de-summable; convert without de-summing."))
    (pred, Q, R)
end

function _refine_quantum(v::AbstractVector{<:Integer}, q::Float64)
    big = Float64[]
    for _ in 1:2
        empty!(big)
        for x in v
            round(x / q) >= 50 && push!(big, x / round(x / q))
        end
        length(big) >= 1000 && (q = sort!(big)[(length(big) + 1) ÷ 2])
    end
    q
end

"Replace each value of `s` by its ion count times the nominal quantum `Q` (count = round(v / q)); exact for rescaled counts."
function counts_to_nominal!(s::SparseSpec, q::Float64, Q::Int)
    @inbounds for k in 1:s.n
        s.val[k] = round(Int64, s.val[k] / q) * Q
    end
    s
end

"""
    measure_box(y, quantum) -> (box, share, n_runs)

The length of the moving sum, from isolated single ions: a bin whose value is exactly one quantum over a run of
consecutive Q1 steps, with nothing at that bin just before and just after the run. The most common run length is
the box; it must hold at least 80 % of such runs, otherwise this throws.
"""
function measure_box(sweeps::Vector{Vector{SparseSpec}}, quantum::Integer)
    lengths = Dict{Int,Int}(); st = BoxScratch()
    for y in sweeps
        measure_box_add!(lengths, st, y, quantum)
    end
    measure_box_result(lengths)
end

"Scratch for `measure_box_add!`: the bins present at the previous and the current Q1 step, with their runs."
struct BoxScratch
    bins::NTuple{2,Vector{UInt32}}; start::NTuple{2,Vector{Int}}; allq::NTuple{2,Vector{Bool}}
end
BoxScratch() = BoxScratch((UInt32[], UInt32[]), (Int[], Int[]), (Bool[], Bool[]))

"""
Add the isolated single-ion run lengths of one sweep `y` to `lengths`. Streams over the Q1 steps, keeping only the
runs open at the previous step (merged with the current spectrum, both sorted by bin): a run at a bin is a maximal
stretch of consecutive steps holding that bin.
"""
function measure_box_add!(lengths::Dict{Int,Int}, st::BoxScratch, y::AbstractVector{SparseSpec}, quantum::Integer)
    nq = length(y); big = typemax(UInt32)
    # a finished run (steps a..b, every value one quantum: `allq`) counts unless it touches the first or last step
    finish(a, b, allq) = (allq && a > 1 && b < nq && (L = b - a + 1; lengths[L] = get(lengths, L, 0) + 1); nothing)
    P = 1; np = 0
    for q in 1:nq
        s = y[q]; C = 3 - P
        pb, ps, pa = st.bins[P], st.start[P], st.allq[P]
        cb, cs, ca = st.bins[C], st.start[C], st.allq[C]
        length(cb) < np + s.n && (resize!(cb, np + s.n); resize!(cs, np + s.n); resize!(ca, np + s.n))
        i = j = 1; nc = 0
        @inbounds while i <= np || j <= s.n
            bp = i <= np ? pb[i] : big; bc = j <= s.n ? s.bin[j] : big
            if bp < bc                                   # the run at bp ended at the previous step
                finish(ps[i], q - 1, pa[i]); i += 1
            elseif bc < bp                               # a new run starts here
                nc += 1; cb[nc] = bc; cs[nc] = q; ca[nc] = s.val[j] == quantum; j += 1
            else                                         # the run continues
                nc += 1; cb[nc] = bc; cs[nc] = ps[i]; ca[nc] = pa[i] && s.val[j] == quantum; i += 1; j += 1
            end
        end
        P = C; np = nc
    end
    lengths                                              # runs still open end at the last step: never counted
end

"The box from the run lengths of `measure_box_add!` (see `measure_box`)."
function measure_box_result(lengths::Dict{Int,Int})
    n = sum(values(lengths); init = 0)
    n >= 200 || throw(ArgumentError("ZT de-summing: only $n isolated single-ion runs; cannot measure the box"))
    box = argmax(lengths); share = lengths[box] / n
    share >= 0.8 || throw(ArgumentError(
        "ZT de-summing: no dominant single-ion run length (most common $box holds $(round(100share, digits = 1)) %)"))
    box, share, n
end

"""
    halve_plan(nq) -> Vector{Tuple{Int, NTuple{3,Tuple{Int,Int}}}}

Halve the de-summed slices of one sweep of `nq` slices: x'_i = (x_{i-1} + 2 x_i + x_{i+1}) / 4 for i = 2, 4, ...
Every slice contributes and half as many slices are written. Each entry is (rep, ((j1, w1), (j2, w2), (j3, w3))):
written as record `rep` (its RT / cycle / experiment), holding sum(w_k x_{j_k}) / sum(w_k) (index 0 = none,
weight 0). At the top edge (nq even) the missing x_{nq+1} is left out and the weights renormalised (/3).

Why: a de-summed slice holds the ions of one Q1 step, often one or two per fragment. Merging neighbours on the raw
TOF bins before centroiding puts more of a fragment's ions into one peak and halves the MS2 scans the search reads;
on the 2/5/10 Da sets it gave as many or more IDs than every slice, with the 2 Da search ~30 % faster.
"""
function halve_plan(nq::Int)
    plan = Tuple{Int, NTuple{3,Tuple{Int,Int}}}[]
    for i in 2:2:nq
        push!(plan, (i, ((i - 1, 1), (i, 2), i < nq ? (i + 1, 1) : (0, 0))))
    end
    plan
end

"Total weight of one `halve_plan` entry (the divisor that keeps a merged slice on the single-slice intensity scale)."
halve_weight(parts::NTuple{3,Tuple{Int,Int}}) = sum(p[2] for p in parts)

"Weighted mean of `centers` over one `halve_plan` entry (the merged slice's labelled Q1 centre)."
halve_center(parts::NTuple{3,Tuple{Int,Int}}, centers) =
    sum(w * _center_at(centers, j) for (j, w) in parts if w > 0) / halve_weight(parts)
_center_at(f::Function, j) = f(j)
_center_at(v::AbstractVector, j) = v[j]

"""
    halve_sweep!(h, x, plan)

h[k] = the integer weighted sum (not yet divided) of the de-summed raw slices `x` named by plan[k], on the raw TOF
bins: exact, and before centroiding, so a fragment that sits in the same raw bins of neighbouring slices adds up
before the centroider sees it.
"""
function halve_sweep!(h::AbstractVector{SparseSpec}, x::AbstractVector{SparseSpec}, plan)
    sp(j) = j > 0 ? x[j] : _EMPTY_SPEC
    for (k, (_, ((a, wa), (b, wb), (c, wc)))) in enumerate(plan)
        merge3!(h[k], sp(a), wa, sp(b), wb, sp(c), wc)
    end
    h
end

"""
    measure_transmission(sweeps, cals, centers; box, halve = false) -> (offset, fwhm, hm_center, w90, w99, signal_to_bg)

With `halve` the transmission is measured on the halved slices (`halve_plan`), relative to each merged slice's
weighted labelled centre.

Q1 transmission of one de-summed slice. An unfragmented precursor also appears in the MS2 spectra at its own m/z, so
the signal at offset d = (m/z of a point) - (labelled Q1 centre of its step), pooled over all steps of the given
summed `sweeps` (de-summed here), traces the transmission on top of the fragment background. The background is the
mean at |d| >= max(6 Da, 3 x box x step). `offset` = signal-weighted mean d; `hm_center` = midpoint of the half-maximum
range. Widths in Da: FWHM, and the central widths holding 90 % and 99 % of the peak area. Throws if
no clear peak stands above the background.
"""
function measure_transmission(sweeps::Vector{Vector{SparseSpec}}, cals::Vector{Vector{NTuple{2,Float64}}},
                              centers::Vector{Float64}; box::Int, halve::Bool = false)
    nq = length(first(sweeps)); x = [SparseSpec() for _ in 1:nq]
    t = transmission_acc(centers, nq; box = box, halve = halve)
    for (y, cal) in zip(sweeps, cals)
        length(y) == nq || throw(ArgumentError("sweeps of different lengths"))
        desum_sweep!(x, y, box)
        transmission_add!(t, x, cal)
    end
    transmission_result(t)
end

"""
    transmission_acc(centers, nq; box, halve) / transmission_add!(t, x, cal) / transmission_result(t)

`measure_transmission` one sweep at a time: `transmission_add!` adds a sweep `x` already de-summed (and clipped) by
`desum_sweep!`, so one de-summing serves both the single-slice and the merged-slice measurement.
"""
function transmission_acc(centers::Vector{Float64}, nq::Int; box::Int, halve::Bool = false)
    # ranges scale with the moving-sum span (box x Q1 step), so wide-window methods (5, 10 Da) fit too
    step = (centers[end] - centers[1]) / (length(centers) - 1); span = box * step
    dmax = max(8.0, 4span); db = max(0.05, span / 50); nb = round(Int, 2dmax / db); farfrom = max(6.0, 3span)
    plan = halve_plan(nq)
    (h = zeros(nb), dmax = dmax, db = db, nb = nb, farfrom = farfrom, halve = halve, centers = centers, plan = plan,
     hs = [SparseSpec() for _ in plan], hcen = [halve_center(pt, centers) for (_, pt) in plan],
     div = halve ? [Float64(halve_weight(pt)) for (_, pt) in plan] : ones(nq))
end

function transmission_add!(t, x::AbstractVector{SparseSpec}, cal::AbstractVector{NTuple{2,Float64}})
    h = t.h; dmax = t.dmax; db = t.db; nb = t.nb; div = t.div
    if !t.halve
        outs = x; cen = t.centers; cl = cal
    else
        outs = halve_sweep!(t.hs, x, t.plan); cen = t.hcen
        cl = [cal[rep] for (rep, _) in t.plan]
    end
    for q in eachindex(outs), k in 1:outs[q].n
        v = outs[q].val[k] / div[q]; v > 0 || continue
        d = bin_to_mz(Float64(outs[q].bin[k]), cl[q]...) - cen[q]
        abs(d) < dmax && (h[clamp(floor(Int, (d + dmax) / db) + 1, 1, nb)] += v)
    end
    t
end

function transmission_result(t)
    h = t.h; dmax = t.dmax; db = t.db; nb = t.nb; farfrom = t.farfrom
    dc(i) = -dmax + (i - 0.5) * db
    far = [abs(dc(i)) >= farfrom for i in 1:nb]
    base = sum(h[far]) / count(far)
    p = max.(h .- base, 0.0); m = argmax(p)
    sb = p[m] / max(base, 1e-9)
    sb >= 3 || throw(ArgumentError("ZT de-summing: no clear Q1 transmission peak (peak/background $(round(sb, digits = 2)))"))
    lo = m; while lo > 1 && p[lo-1] > 0.01p[m]; lo -= 1; end
    hi = m; while hi < nb && p[hi+1] > 0.01p[m]; hi += 1; end
    q = zeros(nb); q[lo:hi] = p[lo:hi]; A = sum(q)
    offset = sum(dc(i) * q[i] for i in lo:hi) / A
    half = findall(>=(0.5q[m]), q); fwhm = (half[end] - half[1] + 1) * db
    hm_center = (dc(half[1]) + dc(half[end])) / 2
    c = cumsum(q) ./ A
    w(f) = (findfirst(>=(0.5 + f / 2), c) - findfirst(>=(0.5 - f / 2), c) + 1) * db
    (offset = offset, fwhm = fwhm, hm_center = hm_center, w90 = w(0.90), w99 = w(0.99), signal_to_bg = sb)
end
