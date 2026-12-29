# ©2026 Washington University
#
# This file is part of Pioneer.jl and is licensed under the
# Washington University non-commercial research license.
# See the LICENSE file in the project root for full terms.

# Unit tests for Whittaker-Henderson smoother (src/utils/ML/wittakerHendersonSmoothing.jl).
#
# Tests the 2nd-order (pentadiagonal LDL') and 3rd-order (banded QR) smoothers used for
# chromatogram smoothing during peak integration. Validates that noisy signals are recovered,
# smoothing strength scales with λ, and edge cases are handled.
#
# Run standalone: julia --project=. test/UnitTests/test_whittaker_henderson.jl
# Run via suite:  julia --project=. test/runtests.jl

if !@isdefined(Pioneer)
    using Test
    using Pioneer
    using Random
    using Statistics
end

using Pioneer: WHWorkspace, whitsmddw!, whitsm_order3!, WHSmooth!

@testset "Whittaker-Henderson Smoother" begin

# ═══════════════════════════════════════════════════════════════════════════════
# WHWorkspace construction
# ═══════════════════════════════════════════════════════════════════════════════

@testset "WHWorkspace" begin
    ws = WHWorkspace(100)
    @test ws.n_max == 100
    @test length(ws.d0) == 100
    @test length(ws.d1) == 99
    @test length(ws.d2) == 98
    @test length(ws.z) == 100
    @test all(ws.z .== 0.0f0)
end

# ═══════════════════════════════════════════════════════════════════════════════
# Smooth constant signal — should return the constant
# ═══════════════════════════════════════════════════════════════════════════════

@testset "constant signal" begin
    n = 50
    ws = WHWorkspace(n)
    x = Float32.(collect(1:n))
    y = fill(5.0f0, n)
    w = ones(Float32, n)

    z = whitsmddw!(ws, x, y, w, n, 1.0f0)

    @test length(z) == n
    @test all(abs.(z .- 5.0f0) .< 0.01f0)
end

# ═══════════════════════════════════════════════════════════════════════════════
# Smooth noisy sine — should recover smooth curve
# ═══════════════════════════════════════════════════════════════════════════════

@testset "noisy Gaussian peak recovery" begin
    Random.seed!(42)
    n = 200
    ws = WHWorkspace(n)
    x = Float32.(collect(LinRange(0.0, 100.0, n)))
    y_clean = Float32.(exp.(-(x .- 50.0f0) .^ 2 ./ 200.0f0))
    y_noisy = y_clean .+ 0.05f0 .* abs.(Float32.(randn(n)))
    w = ones(Float32, n)

    z = whitsmddw!(ws, x, y_noisy, w, n, 100.0f0)

    # Smoothed result should be closer to clean signal than noisy input
    error_noisy = mean((y_noisy .- y_clean) .^ 2)
    error_smooth = mean((z .- y_clean) .^ 2)
    @test error_smooth < error_noisy
end

# ═══════════════════════════════════════════════════════════════════════════════
# λ controls smoothness
# ═══════════════════════════════════════════════════════════════════════════════

@testset "higher λ → smoother output" begin
    Random.seed!(123)
    n = 100
    ws = WHWorkspace(n)
    x = Float32.(collect(1:n))
    y = Float32.(sin.(x ./ 10.0f0) .+ 0.5f0 .* randn(Float32, n))
    w = ones(Float32, n)

    z_low = collect(whitsmddw!(ws, x, y, w, n, 1.0f0))
    z_high = collect(whitsmddw!(ws, x, y, w, n, Float32(1e6)))

    # Measure roughness as sum of squared second differences
    roughness(v) = sum(diff(diff(v)) .^ 2)
    @test roughness(z_high) < roughness(z_low)
end

# ═══════════════════════════════════════════════════════════════════════════════
# λ = 0 → no smoothing (returns weighted input)
# ═══════════════════════════════════════════════════════════════════════════════

@testset "zero lambda returns input" begin
    n = 30
    ws = WHWorkspace(n)
    x = Float32.(collect(1:n))
    y = Float32.(collect(1:n))  # linear
    w = ones(Float32, n)

    z = whitsmddw!(ws, x, y, w, n, 0.0f0)

    @test maximum(abs.(z .- y)) < Float32(1e-4)
end

# ═══════════════════════════════════════════════════════════════════════════════
# Weights — zero weight ignores data point
# ═══════════════════════════════════════════════════════════════════════════════

@testset "zero weight ignores point" begin
    n = 50
    ws = WHWorkspace(n)
    x = Float32.(collect(1:n))
    y = fill(1.0f0, n)
    y[25] = 100.0f0  # outlier
    w = ones(Float32, n)
    w[25] = 0.0f0  # ignore the outlier

    z = whitsmddw!(ws, x, y, w, n, 100.0f0)

    # Smoothed value at the outlier should be close to 1.0, not 100.0
    @test z[25] < 5.0f0
end

# ═══════════════════════════════════════════════════════════════════════════════
# Non-negative output (clamped)
# ═══════════════════════════════════════════════════════════════════════════════

@testset "output non-negative" begin
    n = 50
    ws = WHWorkspace(n)
    x = Float32.(collect(1:n))
    y = Float32.(vcat(zeros(25), ones(25)))
    w = ones(Float32, n)

    z = whitsmddw!(ws, x, y, w, n, 10.0f0)

    @test all(z .>= 0.0f0)
end

# ═══════════════════════════════════════════════════════════════════════════════
# Non-uniform spacing (chromatogram-like)
# ═══════════════════════════════════════════════════════════════════════════════

@testset "non-uniform spacing" begin
    Random.seed!(99)
    n = 80
    ws = WHWorkspace(n)
    # Non-uniform x: denser in the middle (like real chromatograms)
    x_raw = sort(Float32.(rand(n) .* 100.0))
    y = Float32.(exp.(-(x_raw .- 50.0f0) .^ 2 ./ 200.0f0))  # Gaussian peak
    y_noisy = y .+ 0.05f0 .* Float32.(randn(n))
    w = ones(Float32, n)

    z = whitsmddw!(ws, x_raw, y_noisy, w, n, Float32(1e3))

    @test length(z) == n
    @test all(isfinite.(z))
    # Should still find the peak near x=50
    peak_idx = argmax(collect(z))
    @test 30.0f0 < x_raw[peak_idx] < 70.0f0
end

# ═══════════════════════════════════════════════════════════════════════════════
# Small inputs (minimum viable sizes)
# ═══════════════════════════════════════════════════════════════════════════════

@testset "small inputs" begin
    @testset "n=3 (minimum for 2nd difference)" begin
        ws = WHWorkspace(10)
        x = Float32[1.0, 2.0, 3.0]
        y = Float32[1.0, 2.0, 3.0]
        w = Float32[1.0, 1.0, 1.0]
        z = whitsmddw!(ws, x, y, w, 3, 1.0f0)
        @test length(z) == 3
        @test all(isfinite.(z))
    end

    @testset "n=2" begin
        ws = WHWorkspace(10)
        x = Float32[1.0, 2.0]
        y = Float32[1.0, 2.0]
        w = Float32[1.0, 1.0]
        z = whitsmddw!(ws, x, y, w, 2, 1.0f0)
        @test length(z) == 2
        @test all(isfinite.(z))
    end
end

# ═══════════════════════════════════════════════════════════════════════════════
# Workspace reuse — same workspace for different sized problems
# ═══════════════════════════════════════════════════════════════════════════════

@testset "workspace reuse" begin
    ws = WHWorkspace(100)

    # First call with n=50
    x1 = Float32.(collect(1:50))
    y1 = Float32.(sin.(x1 ./ 5.0f0))
    w1 = ones(Float32, 50)
    z1 = collect(whitsmddw!(ws, x1, y1, w1, 50, 100.0f0))

    # Second call with n=30 (smaller)
    x2 = Float32.(collect(1:30))
    y2 = Float32.(cos.(x2 ./ 5.0f0))
    w2 = ones(Float32, 30)
    z2 = collect(whitsmddw!(ws, x2, y2, w2, 30, 100.0f0))

    # Both should produce valid results
    @test length(z1) == 50
    @test length(z2) == 30
    @test all(isfinite.(z1))
    @test all(isfinite.(z2))
    # Results should be different (different signals)
    @test z1[1:30] != z2
end

# ═══════════════════════════════════════════════════════════════════════════════
# 3rd-order smoother (whitsm_order3!)
# ═══════════════════════════════════════════════════════════════════════════════

# Reference: the normal equations (W + λ D₃'D₃) z = W b, solved with enough digits that squaring D₃ does no harm
function order3_reference(x, b, w, λ)
    n = length(x)
    setprecision(BigFloat, 512) do
        X = BigFloat.(x)
        A = zeros(BigFloat, n, n)
        for i in 1:n; A[i, i] = w[i]; end
        for j in 1:n-3
            v = [1 / prod(X[k] - X[l] for l in j:j+3 if l != k) for k in j:j+3]
            A[j:j+3, j:j+3] .+= BigFloat(λ) .* v .* v'
        end
        return max.(Float32.(A \ (BigFloat.(w) .* BigFloat.(b))), 0f0)
    end
end
function order3(x, b, w, λ = 5f-7)
    ws = WHWorkspace(length(x))
    whitsm_order3!(ws, x, b, w, length(x), λ)
    return ws.z
end
peak(x, center, sd) = 1f5 .* exp.(-(x .- center) .^ 2 ./ (2 * sd^2))

@testset "order 3: slices milliseconds apart" begin
    # 2 Da ZT Scan DIA: five Q1 slices 2.5 ms apart in every 1.8 s cycle. x as WHSmooth! passes it: RT (min) / window.
    # λ D₃'D₃ reaches ~1e18 here; a solver that forms it returns noise.
    Random.seed!(5)
    rt = Float32[20 + (1.8 * cycle + 0.0025 * slice) / 60 for cycle in 0:19 for slice in 0:4]
    width = rt[end] - rt[1]
    x = rt ./ width
    b = peak(rt, 20.3f0, 0.06f0) .* (1 .+ 0.1f0 .* randn(Float32, length(rt)))
    w = repeat(Float32[0.3, 0.7, 1.0, 0.7, 0.3], 20)
    z = order3(x, b, w)
    @test z ≈ order3_reference(x, b, w, 5f-7) rtol = 1e-5
    @test abs(rt[argmax(z)] - 20.3f0) < 1.8f0 / 60
    @test maximum(z) ≈ 1f5 rtol = 0.1
end

@testset "order 3: agrees with the reference" begin
    Random.seed!(7)
    for n in (4, 5, 6, 7, 20, 121), trial in 1:5
        x = 20f0 .+ cumsum(0.2f0 .+ rand(Float32, n)) ./ n
        b = peak(x, x[(n + 1) ÷ 2], 0.1f0) .+ 1f3 .* rand(Float32, n)
        w = 0.25f0 .+ 0.75f0 .* rand(Float32, n)
        @test order3(x, b, w) ≈ order3_reference(x, b, w, 5f-7) rtol = 1e-5
        # points below the transmission cutoff have no weight; three others are enough
        keep = randperm(n)[1:max(3, n ÷ 2)]
        w0 = [i in keep ? w[i] : 0f0 for i in 1:n]
        b0 = b .* (w0 .> 0)
        @test order3(x, b0, w0) ≈ order3_reference(x, b0, w0, 5f-7) rtol = 1e-5
    end
end

@testset "order 3: quadratics are not smoothed" begin
    x = Float32.(range(0, 1, 30))
    b = 1 .+ 2 .* x .- x .^ 2
    @test order3(x, b, ones(Float32, 30), 1f0) ≈ b rtol = 1e-5
    @test all(==(0f0), order3(x, -b, ones(Float32, 30)))   # clamped at zero
end

@testset "order 3: workspace larger than the trace, no allocations" begin
    x = Float32.(range(0, 1, 40)); b = peak(x, 0.5f0, 0.1f0); w = ones(Float32, 40)
    ws = WHWorkspace(200)
    fill!(ws.z, -1f0)
    solve!(ws, x, b, w) = whitsm_order3!(ws, x, b, w, 40, 5f-7)
    solve!(ws, x, b, w)
    @test ws.z[1:40] == order3(x, b, w)
    @test all(==(-1f0), ws.z[41:end])
    @test (@allocated solve!(ws, x, b, w)) == 0
end

@testset "WHSmooth!: padding, fixed RT scale, workspace reuse" begin
    rt = Float32.(range(30, 31, 25))
    intensity = peak(rt, 30.5f0, 0.1f0)
    fraction = fill(0.5f0, 25); fraction[3] = 0.1f0        # below the cutoff: no weight
    ws = WHWorkspace(60)
    smooth!(ws, n_pad, rt_scale) = WHSmooth!(ws, intensity, fraction, rt, 25, n_pad, 0.25f0, 1f-6; rt_scale = rt_scale)
    for n_pad in (0, 5), rt_scale in (0f0, 0.33f0)
        for v in (ws.b, ws.w_tmp, ws.x_tmp, ws.z); fill!(v, NaN32); end    # leftovers of an earlier, longer trace
        smooth!(ws, n_pad, rt_scale)
        n = 25 + 2n_pad
        scale = rt_scale > 0 ? rt_scale : rt[end] - rt[1]
        spacing = rt[2] - rt[1]
        x = [rt[1] .- spacing .* (n_pad:-1:1); rt; rt[end] .+ spacing .* (1:n_pad)] ./ scale
        w = [ones(Float32, n_pad); [f >= 0.25f0 ? f : 0f0 for f in fraction]; ones(Float32, n_pad)]
        b = [zeros(Float32, n_pad); [f >= 0.25f0 ? i / f : 0f0 for (i, f) in zip(intensity, fraction)]; zeros(Float32, n_pad)]
        @test ws.z[1:n] ≈ order3_reference(x, b, w, 5f-7) rtol = 1e-5
    end
end

end # top-level testset
