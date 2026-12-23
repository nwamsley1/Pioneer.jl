# ©2026 Washington University
#
# This file is part of Pioneer.jl and is licensed under the
# Washington University non-commercial research license.
# See the LICENSE file in the project root for full terms.

# Acquisition metadata: ZT Scan DIA detection from the data, and what is recorded about a ZT run.

@testset "ZT Scan DIA naming" begin
    @test S.output_stem("run1", false) == "run1"
    @test S.output_stem("run1", true) == "run1.ztd"
end

if !isempty(ZT_DATA_DIR)
    @testset "real data: ZT Scan DIA metadata" begin
        for wiff in filter(endswith(".wiff"), readdir(ZT_DATA_DIR; join = true))
            run = WiffRun(wiff)
            d = S.detect_zt(run)
            @test d.zt && d.repeat_share > 0.5 && d.chance_share < 0.2              # measured 0.66-0.75 / < 0.08
            @test S.acquisition_metadata(run)["acquisition_type"] == "swath"      # decided by the caller
            m = S.acquisition_metadata(run; zt_scan = true, source = "detected")
            @test m["acquisition_type"] == "zt_scan_dia"
            @test m["acquisition_type_source"] == "detected"
            @test !isempty(m["acquisition_method"])
            @test parse(Int, m["q1_bins_per_cycle"]) == length(run.windows)
            @test 0.2 < parse(Float64, m["q1_bin_step_mz"]) < 5                    # 2 Da ZT: 0.40
            @test 0.5 < parse(Float64, m["q1_bin_dwell_ms"]) < 20
        end
    end
end

if !isempty(DATA_DIR)
    @testset "real data: SWATH runs" begin
        for wiff in filter(endswith(".wiff"), readdir(DATA_DIR; join = true))
            run = WiffRun(wiff)
            m = S.acquisition_metadata(run)
            @test m["acquisition_type"] == "swath"
            @test !haskey(m, "q1_bin_step_mz")
            @test startswith(run.instrument_model, "ZenoTOF")                 # the manifest's runs are all ZenoTOF
            d = S.detect_zt(run)
            @test !d.zt && d.repeat_share < 0.15                                    # measured 0.011-0.079
        end
    end
end
