# ©2026 Washington University
#
# This file is part of Pioneer.jl and is licensed under the
# Washington University non-commercial research license.
# See the LICENSE file in the project root for full terms.

# A synthetic ZT Scan DIA run for the precompile workload (included by snoop.jl), so a built app has the ZT-only code
# compiled without shipping or downloading ZT data: detection, de-summing and halving at conversion
# (SciexWiff.synthetic_zt_run builds the run in memory, convert_run writes `<name>.ztd.scxs`), then the de-summed
# search (per-cycle Q1 features, PSM collapse, de-summed quad tuning).
#
# Precursors come from a library: target precursors elute as Gaussians placed by their library iRT, with their library
# fragments (spline intensities at `nce`, floored at 5 % of the base peak so the fragment index's top fragments all
# match) and some unfragmented precursor in MS2.

using Arrow, Random

"Library precursors to simulate, in `[mz_lo, mz_hi]`: m/z, charge, RT (min, from iRT), abundance and fragments."
function synthetic_zt_precursors(lib_dir::AbstractString; n::Int = 1000, nce::Real = 26, mz_lo::Real = 500,
                                 mz_hi::Real = 600, minutes::Real = 2.0, seed::Int = 1)
    rng = Xoshiro(seed)
    t = Arrow.Table(joinpath(lib_dir, "precursors_table.arrow"))
    frags = Pioneer.deserialize_from_jls(joinpath(lib_dir, "detailed_fragments.jls"))
    ranges = Pioneer.deserialize_from_jls(joinpath(lib_dir, "precursor_to_fragment_indices.jls"))
    knots = Tuple(Float32.(Pioneer.deserialize_from_jls(joinpath(lib_dir, "spline_knots.jls"))))
    spline = Pioneer.prepare_spline_fractions(Float32(nce), knots)
    pool = [i for i in eachindex(t.mz) if !t.is_decoy[i] && mz_lo <= t.mz[i] <= mz_hi]
    picks = shuffle!(rng, pool)[1:min(n, length(pool))]
    irt_lo, irt_hi = extrema(t.irt[i] for i in picks)
    precs = map(picks) do pid
        fr = frags[ranges[pid]:ranges[pid+1]-1]
        ints = max.(Float64[Pioneer.splevl_prepared(f.intensity, spline) for f in fr], 0.0)
        ints = max.(ints ./ max(maximum(ints; init = 0.0), eps()), 0.05)
        (mz = Float64(t.mz[pid]), charge = Int(t.prec_charge[pid]),
         rt_min = 0.15 + (t.irt[pid] - irt_lo) / max(irt_hi - irt_lo, eps()) * (minutes - 0.3),
         abundance = 30.0 * exp(0.5 * randn(rng)), frag_mz = Float64[f.mz for f in fr], frag_int = ints)
    end
    filter(p -> !isempty(p.frag_mz), precs)
end

"""
    write_synthetic_zt_scxs(lib_dir, out_dir; name = "synthetic_zt") -> path

Build the synthetic ZT run from `lib_dir`'s precursors and convert it exactly as `convertSciex` converts a `.wiff`
(detection, then de-summed conversion). Errors unless it is detected as ZT Scan DIA.
"""
function write_synthetic_zt_scxs(lib_dir::AbstractString, out_dir::AbstractString; name::AbstractString = "synthetic_zt",
                                 n::Int = 200, minutes::Real = 0.6, mz_lo::Real = 500, mz_hi::Real = 550)
    precs = synthetic_zt_precursors(lib_dir; n = n, minutes = minutes, mz_lo = mz_lo, mz_hi = mz_hi)
    lo, hi = extrema(p.mz for p in precs)
    # Q1 steps of 1.02 Da starting off a whole m/z, as on the instrument: on a whole-number grid, peptide mass defects
    # would pile the transmission measurement's m/z offsets into one spike
    run = Pioneer.SciexWiff.synthetic_zt_run(precs; q1_lo = floor(lo) - 2.63, q1_hi = ceil(hi) + 3, step = 1.02, minutes = minutes,
                                                name = name)
    params = Pioneer.sciex_run_params(run, name)
    params.zt_scan || error("synthetic ZT run was not detected as ZT Scan DIA")
    rm(out_dir; force = true, recursive = true)
    Pioneer.SciexWiff.convert_run(run, out_dir; params = params, name = name).scxs
end

"Fail the target if a de-summed search stage did not run, or quad tuning fell back instead of fitting."
function check_zt_search_ran(results_dir::AbstractString)
    log = read(joinpath(results_dir, "pioneer_search_debug.log"), String)
    occursin(r"QuadTuning \[[^\]]+\]: only \d+ PSMs collected", log) &&
        error("ZT quad tuning fell back to its default model; the de-summed fit was not exercised")
    for (what, pattern) in (("de-summed acquisition mode", "de-summed ZT Scan, searched as DIA"),
                            ("de-summed Q1 features", "De-summed Q1 features:"),
                            ("de-summed PSM collapse", "De-summed PSM collapse:"))
        occursin(pattern, log) || error("ZT stage did not run on the synthetic data: $what")
    end
    return nothing
end
