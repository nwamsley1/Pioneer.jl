# ©2026 Washington University
#
# This file is part of Pioneer.jl and is licensed under the
# Washington University non-commercial research license.
# See the LICENSE file in the project root for full terms.

# ZT Scan DIA de-summing: the inverse is exact, the streamed conversion equals de-summing whole sweeps, and
# `check_desum` catches a wrong box and missing records.

using Random, Logging

_spec(d::Dict{UInt32,Int}) = (b = sort!(collect(keys(d))); S.SparseSpec(length(b), b, Int64[d[k] for k in b]))
_same(a, b) = a.n == b.n && a.bin[1:a.n] == b.bin[1:b.n] && a.val[1:a.n] == b.val[1:b.n]

# precursors spread over the run; `box = 6` has the divisors 2 and 3
function _zt_run(; q1_hi = 540.0, minutes = 0.5, box = 6)
    rng = Xoshiro(3)
    precs = [(mz = 500 + 35rand(rng), charge = 2, rt_min = minutes * rand(rng), abundance = 30exp(0.5randn(rng)),
              frag_mz = sort(200 .+ 900rand(rng, 8)), frag_int = rand(rng, 8)) for _ in 1:150]
    S.synthetic_zt_run(precs; q1_lo = 495.37, q1_hi = q1_hi, step = 1.02, box = box, minutes = minutes)
end
_zt_params(; kw...) = S.ConvertParams(; format = :scxs, zt_scan = true,
                                      centroid = S.CentroidParams(min_bins = 1, sigma = 2.5), kw...)

function _cycle!(run, c, p, box)
    E = S.experiments_per_cycle(run); wk = S.Worker(); S.start_batch!(wk, 1)
    slots = Dict{Int,S.ScanResult}()
    S.process_cycle!(wk, run, c, p, false, true, box, true, r -> (slots[r] = S.ScanResult()))
    wk, slots
end
_block(res) = res.arena.z[res.zoff+1:res.zoff+res.nz]

@testset "ZT de-summing" begin
    @testset "exact inverse" begin
        rng = Xoshiro(1)
        for box in (1, 2, 5, 6), nq in (3, 20, 21)
            xd = [Dict{UInt32,Int}(UInt32(8rand(rng, 1:60)) => 100rand(rng, 1:4) for _ in 1:15) for _ in 1:nq]
            y = [_spec(mergewith(+, xd[max(1, q - box + 1):q]...)) for q in 1:nq]
            x = [S.SparseSpec() for _ in 1:nq]
            @test S.desum_sweep!(x, y, box) == (0, 0)
            @test all(_same(x[q], _spec(xd[q])) for q in 1:nq)
        end
    end

    @testset "streamed cycle = whole sweep (nq $(isodd(nq) ? "odd" : "even"), halve $halve)" for
            (q1_hi, nq) in ((540.0, 44), (541.0, 45)), halve in (true, false)
        run = _zt_run(; q1_hi = q1_hi); @test length(run.windows) == nq
        E = nq + 1; c = 15; p = _zt_params(halve = halve)
        wk, slots = _cycle!(run, c, p, 6)
        ref = S.Worker(); S.start_batch!(ref, 1)
        y = S.read_sweep!(ref, run, c); x = [S.SparseSpec() for _ in 1:nq]; S.desum_sweep!(x, y, 6)
        plan = halve ? S.halve_plan(nq) : [(q, nothing) for q in 1:nq]
        out = halve ? S.halve_sweep!([S.SparseSpec() for _ in plan], x, plan) : x
        @test sort(collect(keys(slots))) == vcat((c - 1) * E + 1, [(c - 1) * E + 1 + q for (q, _) in plan])
        for (k, (q, parts)) in enumerate(plan)
            r = (c - 1) * E + 1 + q; W = parts === nothing ? 1 : S.halve_weight(parts)
            keep = [i for i in 1:out[k].n if out[k].val[i] > 0]
            ref.sb.bin = out[k].bin[keep]; ref.sb.intensity = UInt32[max(1, round(Int, out[k].val[i] / W)) for i in keep]
            ref.sb.n = length(keep); ref.sb.cal_a, ref.sb.cal_b = ref.cal[q]
            res = S.finish_scan!(S.ScanResult(), ref, run, r, p, false, true, UInt64(0), UInt64(0))
            @test _block(res) == _block(slots[r]) && res.n == slots[r].n
        end
    end

    @testset "check_desum, box $box (true 6)" for box in 1:8
        run = _zt_run(); chk = [_cycle!(run, c, _zt_params(), box)[1].chk for c in 5:25]
        d = S.check_desum(chk)
        if box == 6
            @test d.error === nothing && isempty(d.bad) && d.nneg == 0 && d.repeat_share < 0.1
        elseif box in (1, 2, 3)      # divisors: no negatives, only the repeats show it
            @test d.nneg == 0 && occursin("repeat", d.error)
        else
            @test occursin("negative", d.error) && length(d.bad) == 21
        end
    end

    @testset "missing records" begin
        run = _zt_run(minutes = 2.0); E = S.experiments_per_cycle(run)
        conv(run, out) = (io = IOBuffer(); (S.convert_run(run, out; params = _zt_params(), name = "r", log = io), String(take!(io))))
        good, log = with_logger(() -> conv(run, mktempdir()), NullLogger())
        @test occursin("check passed:", log)
        m = S.open_scxs(good.scxs).meta
        @test m["zt_desum_sweeps_failed"] == "0" && m["zt_desum_sweeps"] == "120"
        # one record of one sweep: converted, with a warning naming the cycle
        run.index.block_size[(47 - 1) * E + 20] = 0
        one, _ = @test_logs (:warn, r"1 of 120 ZT sweeps.*47 \(") match_mode = :any conv(run, mktempdir())
        @test S.open_scxs(one.scxs).meta["zt_desum_sweeps_failed"] == "1"
        # the same record in many sweeps: stopped, and no output left behind
        for c in 1:4:(length(run) ÷ E); run.index.block_size[(c - 1) * E + 20] = 0; end
        out = mktempdir()
        @test_throws r"negative ion counts" conv(run, out)
        @test isempty(readdir(out))
    end
end
