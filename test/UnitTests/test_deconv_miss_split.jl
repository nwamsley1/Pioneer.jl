# ©2026 Washington University
#
# This file is part of Pioneer.jl and is licensed under the
# Washington University non-commercial research license.
# See the LICENSE file in the project root for full terms.

# The PoissonMM and Huber solvers skip miss rows (unmatched, zero observed intensity, one
# synthetic row per entry): their residual is nzval * w, so it never has to be read or
# updated. Flagging the same entries as matched disables the skip, so solving the same
# matrix both ways compares the fast path against the full one.

# Names are qualified (no `using Pioneer: ...`): other unit-test files in the same runner
# define their own aliases for some of them in Main.
using Test, Random

# Overlapping precursors: each column matches peaks shared with other columns, then has
# misses on its own rows above every peak index.
function miss_split_problem(; n_peaks = 40, n_cols = 12, n_match = 6, n_miss = 4, seed = 7)
    rng = MersenneTwister(seed)
    w_true = Float32.(1f4 .* (1 .+ 9 .* rand(rng, n_cols)))
    w_true[3] = 0f0                                   # an absent precursor
    cols = [sort(randperm(rng, n_peaks)[1:n_match]) for _ in 1:n_cols]
    h = [Float32.(rand(rng, n_match + n_miss) .+ 0.05f0) for _ in 1:n_cols]
    obs = zeros(Float32, n_peaks)
    for c in 1:n_cols, (k, p) in enumerate(cols[c])
        obs[p] += h[c][k] * w_true[c]
    end
    obs .= obs .* (1 .+ 0.05f0 .* randn(rng, Float32, n_peaks)) .+ 1f0   # noise, all peaks observed
    nnz = n_cols * (n_match + n_miss)
    rowval = zeros(Int64, nnz); nzval = zeros(Float32, nnz); x = zeros(Float32, nnz)
    matched = falses(nnz); colptr = zeros(Int64, n_cols + 1)
    e = 0; miss_row = n_peaks
    for c in 1:n_cols
        colptr[c] = e + 1
        for k in 1:n_match
            e += 1; rowval[e] = cols[c][k]; nzval[e] = h[c][k]; x[e] = obs[cols[c][k]]; matched[e] = true
        end
        for k in 1:n_miss
            e += 1; miss_row += 1; rowval[e] = miss_row; nzval[e] = h[c][n_match + k]
        end
    end
    colptr[end] = e + 1
    build(flags) = Pioneer.SparseArrayFused{Int64, Float32}(nnz, miss_row, n_cols, copy(rowval), copy(nzval), copy(x),
        UInt8[Pioneer.pack_meta(f, 0x00) for f in flags], zeros(UInt8, nnz), copy(colptr))
    return build(matched), build(trues(nnz))
end

function run_solver(solver, H, w0)
    w = copy(w0); r = zeros(Float32, H.m); μ = zeros(Float32, H.m); y = zeros(Float32, H.m)
    conv, _ = Pioneer.solve_deconvolution!(solver, H, r, w, zeros(Float32, H.n), μ, y, 1000, 0.01f0)
    return w, r, μ, conv
end

@testset "deconvolution miss split" begin
    @testset "set_miss_starts!" begin
        # col 1: 2 matches + 2 misses; col 2: matches only; col 3: trailing unmatched entry
        # with an observed intensity is not a miss
        flags = Bool[1, 1, 0, 0, 1, 1, 1, 0]
        x     = Float32[5, 5, 0, 0, 5, 5, 5, 3]
        H = Pioneer.SparseArrayFused{Int64, Float32}(8, 10, 3, [1, 2, 9, 10, 1, 3, 2, 4], ones(Float32, 8), x,
            UInt8[Pioneer.pack_meta(f, 0x00) for f in flags], zeros(UInt8, 8), [1, 5, 7, 9])
        Pioneer.set_miss_starts!(H)
        @test H.miss_start[1:3] == [3, 7, 9]
    end

    H_split, H_full = miss_split_problem()
    w0 = fill(1f3, H_split.n)
    # the fast path is active only for H_split: 4 misses per column there, none in H_full
    Pioneer.set_miss_starts!(H_split); Pioneer.set_miss_starts!(H_full)
    @test all(H_split.colptr[c + 1] - H_split.miss_start[c] == 4 for c in 1:H_split.n)
    @test all(H_full.miss_start[c] == H_full.colptr[c + 1] for c in 1:H_full.n)

    @testset "PoissonMM matches the full path" begin
        ws, _, μs, cs = run_solver(Pioneer.PoissonMMSolver(), H_split, w0)
        wf, _, μf, cf = run_solver(Pioneer.PoissonMMSolver(), H_full, w0)
        @test cs && cf
        @test isapprox(ws, wf; rtol = 1f-6)
        @test isapprox(μs[1:H_split.m], μf[1:H_split.m]; rtol = 1f-6)
    end

    @testset "Huber matches the full path within tolerance" begin
        solver = Pioneer.HuberSolver(300f0, 0f0, 50, 100, 10f0, 10f0, Pioneer.NoNorm())
        ws, rs, _, cs = run_solver(solver, H_split, w0)
        wf, _, _, cf = run_solver(solver, H_full, w0)
        @test cs && cf
        @test maximum(abs.(ws .- wf)) <= 0.02f0 * maximum(wf)
        # r on return equals H*w - x, miss rows exactly nzval * w
        r_exact = zeros(Float32, H_split.m)
        Pioneer.initResiduals!(r_exact, H_split, ws)
        @test maximum(abs.(rs[1:H_split.m] .- r_exact)) <= 1f-4 * maximum(abs, r_exact)
        for col in 1:H_split.n, k in H_split.miss_start[col]:(H_split.colptr[col + 1] - 1)
            @test rs[H_split.rowval[k]] == H_split.nzval[k] * ws[col]
        end
    end
end
