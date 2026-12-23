# ©2026 Washington University
#
# This file is part of Pioneer.jl and is licensed under the
# Washington University non-commercial research license.
# See the LICENSE file in the project root for full terms.

# SCIEX `.wiff` + `.wiff.scan` SWATH runs -> `.scxs` runs (SciexWiff, src/vendor/SciexWiff), which SearchDIA reads directly.


const CONVERT_SCIEX_APP_NAME = "convertSciex"

"""
Centroid smoothing sigma for de-summed ZT runs, in steps of 8 raw TOF units (one step is a fixed slice of flight
time, identical on every file measured: 13.8 ppm at m/z 200, 6.2 ppm at m/z 1000). One value for every ZT method:
a sweep of 1.0-3.0 on 2, 5 and 10 Da was flat at 2.0-2.5 for all three, and 2.5 gave the most IDs overall.
(Non-de-summed runs keep SciexWiff's default.)
"""
const ZT_DESUM_SIGMA = 2.5

"""
    convertSciex(path; output_dir = "", zt_scan = nothing) -> Vector{String}

Convert SCIEX `.wiff` + `.wiff.scan` runs to `.scxs` runs for SearchDIA. `path` is one `.wiff` file or a folder
containing them; each `X.wiff` needs its `X.wiff.scan` (or `X.scan`) beside it. Each run becomes
`<output_dir>/<name>.scxs`; `output_dir` defaults to `scxs_out` next to the input. `.wiff2`-only runs are not
supported (the `.wiff2` format is encrypted); convert those with msConvert and `convertMzML`. Returns the `.scxs`
paths.

ZT Scan DIA is detected per run from the data (`SciexWiff.detect_zt`: its MS2 spectra are moving sums over Q1, so
ions repeat exactly from one MS2 scan to the next). ZT runs are de-summed and written as `<name>.ztd.scxs`
(`acquisition_type = zt_scan_dia_desummed`), which SearchDIA searches as overlapping DIA; other runs as
`<name>.scxs`. The detection evidence is printed and stored in each run's metadata (`zt_detect_*`).

Advanced overrides, rarely needed: `zt_scan = true / false` forces every run to be treated as ZT / not ZT (a
warning is printed for runs where the detection disagrees).
"""
function convertSciex(path::AbstractString; output_dir::AbstractString = "",
                      zt_scan::Union{Nothing, Bool} = nothing)
    src = rstrip(expanduser(String(path)), ['/', '\\'])
    is_wiff(p) = isfile(p) && endswith(lowercase(p), ".wiff")
    runs = if is_wiff(src)
        [src]
    elseif isdir(src)
        sort!(filter(is_wiff, readdir(src; join = true)))
    else
        throw(ArgumentError("$path is not a SCIEX .wiff file or a folder containing them"))
    end
    isempty(runs) && throw(ArgumentError("No SCIEX .wiff files in $path"))
    out = isempty(output_dir) ? joinpath(is_wiff(src) ? dirname(src) : src, "scxs_out") : expanduser(String(output_dir))
    mkpath(out)

    println("$(CONVERT_SCIEX_APP_NAME) $(get_pioneer_version())")
    println("Input : $(length(runs)) .wiff file$(length(runs) == 1 ? "" : "s") from $src")
    println("Output: $out  (threads: $(Threads.nthreads()))")
    zt_scan === nothing ||
        println("Mode  : forced ", zt_scan ? "ZT Scan DIA" : "not ZT Scan DIA", " for every run (override)")
    written = String[]
    for (i, w) in enumerate(runs)
        name = splitext(basename(w))[1]
        println("\n[$i/$(length(runs))] $name")
        t = @elapsed begin
            t0 = time()
            run = SciexWiff.WiffRun(w)            # opened once, for detection and conversion
            params = sciex_run_params(run, name; zt_scan = zt_scan)
            paths = SciexWiff.convert_run(run, out; params = params, name = name, t_start = t0)
        end
        push!(written, paths.scxs)
        println("[$i/$(length(runs))] $name -> $(basename(paths.scxs)) in $(round(t; digits = 1)) s")
    end
    return written
end

"""
    sciex_run_params(run, name; zt_scan = nothing) -> SciexWiff.ConvertParams

Detect whether one run is ZT Scan DIA, print the decision with its evidence, and return its conversion settings.
ZT runs are de-summed (vendor/SciexWiff/Desum.jl): every MS2 spectrum becomes the ions of its own Q1 step,
neighbouring steps are merged (1,2,1)/4 and every other one kept, and the run is written as ordinary overlapping
DIA windows (<name>.ztd.scxs) at the transmission measured on the run itself.
"""
sciex_run_params(wiff::AbstractString, name::AbstractString; zt_scan::Union{Nothing, Bool} = nothing) =
    sciex_run_params(SciexWiff.WiffRun(wiff), name; zt_scan = zt_scan)

function sciex_run_params(run::SciexWiff.WiffRun, name::AbstractString; zt_scan::Union{Nothing, Bool} = nothing)
    d = SciexWiff.detect_zt(run)
    ev = @sprintf("%.1f %% of MS2 points repeat exactly in the next scan; ZT from %.0f %%, chance level here %.1f %%",
                  100 * d.repeat_share, 100 * SciexWiff.ZT_REPEAT_THRESHOLD, 100 * d.chance_share)
    zt = zt_scan === nothing ? d.zt : zt_scan
    if zt_scan !== nothing && zt_scan != d.zt
        @warn "$name: forced $(zt_scan ? "ZT Scan DIA" : "not ZT Scan DIA"), but the data look " *
              "$(d.zt ? "like ZT Scan DIA" : "not ZT Scan DIA") ($ev). Following the override."
    end
    println("Mode  : ", zt ? "ZT Scan DIA, de-summed" : "SWATH / stepped DIA",
            zt_scan === nothing ? " (detected: $ev)" : " (override; $ev)")
    centroid = zt ? SciexWiff.CentroidParams(min_bins = 1, sigma = ZT_DESUM_SIGMA) : SciexWiff.CentroidParams()
    SciexWiff.ConvertParams(format = :scxs, zt_scan = zt, centroid = centroid,
                            zt_source = zt_scan === nothing ? "detected" : "user",
                            zt_detection = SciexWiff.zt_detection_metadata(d))
end

function show_convert_sciex_help(io::IO = stdout)
    println(io, "$(CONVERT_SCIEX_APP_NAME) $(get_pioneer_version())")
    println(io)
    println(io, "Usage: $(CONVERT_SCIEX_APP_NAME) WIFF_PATH [options]")
    println(io)
    println(io, "Arguments:")
    println(io, "  WIFF_PATH                  SCIEX .wiff file (with its .wiff.scan), or a folder containing them")
    println(io)
    println(io, "Options:")
    println(io, "  -o, --output-dir <path>   Output directory for .scxs runs (default: <input_dir>/scxs_out)")
    println(io, "      --version             Show version information")
    println(io, "  -h, --help                Show help information")
    println(io)
    println(io, "ZT Scan DIA runs are detected automatically, run by run, and de-summed (written as <name>.ztd.scxs).")
    println(io)
    println(io, "Advanced (overrides the detection; rarely needed):")
    println(io, "      --zt                  Treat every run as ZT Scan DIA")
    println(io, "      --no-zt               Treat every run as SWATH / stepped DIA")
end

# Entry point for PackageCompiler
function main_convertSciex(argv = ARGS)::Cint
    args = String[a for a in argv]
    try
        if isempty(args) || any(in(("-h", "--help")), args)
            show_convert_sciex_help()
            return isempty(args) ? 1 : 0
        end
        if "--version" in args
            println("$(CONVERT_SCIEX_APP_NAME) $(get_pioneer_version())")
            return 0
        end
        path = ""; output_dir = ""; zt_scan = nothing
        i = 1
        while i <= length(args)
            a = args[i]
            if a == "-o" || a == "--output-dir"
                i += 1
                i > length(args) && throw(ArgumentError("Missing value for $a"))
                output_dir = args[i]
            elseif a == "--zt" || a == "--no-zt"
                zt_scan === nothing || zt_scan == (a == "--zt") ||
                    throw(ArgumentError("--zt and --no-zt cannot both be given"))
                zt_scan = a == "--zt"
            elseif startswith(a, "-")
                throw(ArgumentError("Unknown option: $a"))
            elseif isempty(path)
                path = a
            else
                throw(ArgumentError("Unexpected argument: $a"))
            end
            i += 1
        end
        convertSciex(path; output_dir = output_dir, zt_scan = zt_scan)
    catch e
        println(sprint(showerror, e))
        e isa ArgumentError && show_convert_sciex_help()
        return 1
    end
    return 0
end
