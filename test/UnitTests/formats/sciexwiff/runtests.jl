# ©2026 Washington University
#
# This file is part of Pioneer.jl and is licensed under the
# Washington University non-commercial research license.
# See the LICENSE file in the project root for full terms.

# SciexWiff (src/vendor/SciexWiff, folded in from SciexWiff.jl). Wrapped in a module so the submodule's exports
# (ConvertParams, bin_to_mz, ...) do not leak into the shared test namespace or clash with TimsSlices'.
module SciexWiffTests
using Test
using Pioneer
using Pioneer.SciexWiff

# Real-data tests run only when a data directory is given (PIONEER_FORMATS_TEST_DATA, or SciexWiff's SCIEXWIFF_DATA).
const DATA_DIR = get(ENV, "PIONEER_FORMATS_TEST_DATA", get(ENV, "SCIEXWIFF_DATA", ""))
# ZT Scan DIA runs for the acquisition-metadata tests (SCIEXWIFF_ZT_DATA).
const ZT_DATA_DIR = get(ENV, "SCIEXWIFF_ZT_DATA", "")
# The truncated SCIEX fixture: downloaded from Zenodo into temp/zenodo by .github/actions/precompile-data
# (PIONEER_FORMATS_FIXTURES overrides the directory).
const FIXTURES = get(ENV, "PIONEER_FORMATS_FIXTURES", joinpath(pkgdir(Pioneer), "temp", "zenodo"))
const FIXTURE_WIFF = joinpath(FIXTURES, "sciex_wiff_fixture", "BenchSample_B_nswath4_25ng.wiff")

@testset "SciexWiff" begin
    include("test_cfb.jl")
    include("test_scan.jl")
    include("test_container.jl")
    include("test_metadata.jl")
    include("test_desum.jl")
    if isfile(FIXTURE_WIFF)
        include("test_fixture.jl")
    else
        @warn "SCIEX .wiff fixture not found at $FIXTURE_WIFF (Zenodo download); skipping fixture tests"
    end
end

end # module SciexWiffTests
