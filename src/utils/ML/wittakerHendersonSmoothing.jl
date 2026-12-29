# ©2026 Washington University
#
# This file is part of Pioneer.jl and is licensed under the
# Washington University non-commercial research license.
# See the LICENSE file in the project root for full terms.

"""
    WHWorkspace

Pre-allocated workspace for the Whittaker-Henderson solvers.
Create one per thread, reuse across all calls. Zero allocations per solve.
"""
mutable struct WHWorkspace
    # Pentadiagonal system bands (Float64 for numerical stability).
    # d1-d3 hold the off-diagonals of R in the 3rd-order (QR) smoother.
    d0::Vector{Float64}
    d1::Vector{Float64}
    d2::Vector{Float64}
    d3::Vector{Float64}
    # LDL' factors
    ld1::Vector{Float64}
    ld2::Vector{Float64}
    diag::Vector{Float64}
    # Solve temporaries
    rhs::Vector{Float64}
    z_f64::Vector{Float64}
    z::Vector{Float32}
    h::Vector{Float64}
    # WHSmooth! temporaries (eliminate per-call allocations)
    w_tmp::Vector{Float32}
    x_tmp::Vector{Float32}
    # Integration temporaries (raw signal buffer, second derivative)
    b::Vector{Float32}
    u2::Vector{Float32}
    n_max::Int
end

function WHWorkspace(n_max::Int)
    WHWorkspace(
        zeros(Float64, n_max),            # d0
        zeros(Float64, n_max - 1),        # d1
        zeros(Float64, n_max - 2),        # d2
        zeros(Float64, max(n_max - 3, 0)),# d3
        zeros(Float64, n_max - 1),        # ld1
        zeros(Float64, n_max - 2),        # ld2
        zeros(Float64, n_max),            # diag
        zeros(Float64, n_max),     # rhs
        zeros(Float64, n_max),     # z_f64
        zeros(Float32, n_max),     # z
        zeros(Float64, n_max - 1), # h
        zeros(Float32, n_max),     # w_tmp
        zeros(Float32, n_max),     # x_tmp
        zeros(Float32, n_max),     # b
        zeros(Float32, n_max),     # u2
        n_max
    )
end

"""
    build_DtD_bands!(ws, x, n, λ)

Compute the 5 bands of λ*D'D directly from the sample positions x[1:n].
D is the (n-2)xn second divided difference matrix.

Row j of D (j=1,...,n-2) has nonzeros at columns j, j+1, j+2:
  D[j,j]   = 1 / (h_j * (h_j + h_{j+1}))
  D[j,j+1] = -1 / (h_j * h_{j+1})
  D[j,j+2] = 1 / (h_{j+1} * (h_j + h_{j+1}))

D'D = sum_j (row_j)' * (row_j), a sum of rank-1 outer products.
Each contributes to a 3x3 block at (j:j+2, j:j+2).
We accumulate only the upper triangle (symmetric), storing 3 bands.
"""
function build_DtD_bands!(ws::WHWorkspace, x::AbstractVector{Float32}, n::Int, λ::Float32)
    h = ws.h
    d0 = ws.d0
    d1 = ws.d1
    d2 = ws.d2
    λ64 = Float64(λ)

    # Zero the bands
    @inbounds for i in 1:n
        d0[i] = 0.0
    end
    @inbounds for i in 1:n-1
        d1[i] = 0.0
        h[i] = Float64(x[i+1]) - Float64(x[i])
    end
    @inbounds for i in 1:n-2
        d2[i] = 0.0
    end

    # Accumulate D'D from each row of D
    @inbounds for j in 1:n-2
        hj = h[j]
        hj1 = h[j+1]
        s = hj + hj1

        # Row j entries of D (Newton divided difference)
        a = 1.0 / (hj * s)
        b = -1.0 / (hj * hj1)
        c = 1.0 / (hj1 * s)

        # Rank-1 update: D'D += [a; b; c] * [a, b, c]'
        d0[j]   += λ64 * a * a
        d0[j+1] += λ64 * b * b
        d0[j+2] += λ64 * c * c

        d1[j]   += λ64 * a * b
        d1[j+1] += λ64 * b * c

        d2[j]   += λ64 * a * c
    end

    return nothing
end

"""
    whitsmddw!(ws, x, y, w, n, λ)

Zero-allocation Whittaker-Henderson smoother using pentadiagonal LDL' factorization.

Solves (W + λ D'D) z = W y where M = W + λ D'D is symmetric positive definite pentadiagonal.

All storage is pre-allocated in `ws`. Returns a view into `ws.z[1:n]`.
"""
function whitsmddw!(ws::WHWorkspace,
                     x::AbstractVector{Float32},
                     y::AbstractVector{Float32},
                     w::AbstractVector{Float32},
                     n::Int,
                     λ::Float32)

    d0 = ws.d0
    d1 = ws.d1
    d2 = ws.d2
    ld1 = ws.ld1
    ld2 = ws.ld2
    diag = ws.diag
    rhs = ws.rhs
    z64 = ws.z_f64
    z = ws.z

    # Step 1: Build λ*D'D bands (Float64)
    build_DtD_bands!(ws, x, n, λ)

    # Step 2: Add W to main diagonal
    @inbounds for i in 1:n
        d0[i] += Float64(w[i])
    end

    # Step 3: Form RHS = w .* y (Float64)
    @inbounds for i in 1:n
        rhs[i] = Float64(w[i]) * Float64(y[i])
    end

    # Step 4: LDL' factorization of the symmetric pentadiagonal matrix
    #
    # M is symmetric with bands d0 (main), d1 (off-1), d2 (off-2).
    # We factor M = L D L' where L is unit lower triangular with bandwidth 2.
    #
    # L stored as: ld1[i] = L[i+1, i], ld2[i] = L[i+2, i]
    # D stored as: diag[i] = D[i,i]

    # Row 1
    @inbounds diag[1] = d0[1]

    # Row 2
    if n >= 2
        @inbounds begin
            ld1[1] = d1[1] / diag[1]
            diag[2] = d0[2] - ld1[1] * d1[1]
        end
    end

    # Rows 3..n
    @inbounds for i in 3:n
        ld2[i-2] = d2[i-2] / diag[i-2]
        ld1[i-1] = (d1[i-1] - ld2[i-2] * ld1[i-2] * diag[i-2]) / diag[i-1]
        diag[i] = d0[i] - ld1[i-1]^2 * diag[i-1] - ld2[i-2]^2 * diag[i-2]
    end

    # Step 5: Forward solve L*y' = rhs
    @inbounds z64[1] = rhs[1]
    if n >= 2
        @inbounds z64[2] = rhs[2] - ld1[1] * z64[1]
    end
    @inbounds for i in 3:n
        z64[i] = rhs[i] - ld1[i-1] * z64[i-1] - ld2[i-2] * z64[i-2]
    end

    # Step 6: Diagonal solve D*y'' = y'
    @inbounds for i in 1:n
        z64[i] = z64[i] / diag[i]
    end

    # Step 7: Back solve L'*z = y''
    @inbounds for i in n-1:-1:1
        z64[i] -= ld1[i] * z64[i+1]
        if i + 2 <= n
            z64[i] -= ld2[i] * z64[i+2]
        end
    end

    # Step 8: Convert to Float32 and clamp negatives
    @inbounds for i in 1:n
        z[i] = max(Float32(z64[i]), 0f0)
    end

    return @view z[1:n]
end

# When > 0, WHSmooth! uses a pure 3rd-order difference penalty with this λ (banded
# QR solve) instead of the 2nd-order pentadiagonal smoother. Default
# 5e-7 is the swept optimum (median CV minimum on MTAC + Exploris; over-smoothing
# knee at ~1e-6). Set `Pioneer.WH_ORDER3_LAMBDA[] = 0f0` to fall back to 2nd order.
const WH_ORDER3_LAMBDA = Ref{Float32}(5f-7)

"""
    rotate_row(d, δ, v) -> (d′, δ′, c, s)

Square-root-free Givens rotation of a row with weight `δ` and leading entry `v` into a row of R with weight `d` and unit
diagonal. `d == 0` (a point without data) takes the row over completely and leaves `δ′ = 0`.
"""
@inline function rotate_row(d::Float64, δ::Float64, v::Float64)
    δv = δ * v
    d′ = muladd(δv, v, d)
    empty = d′ == 0.0                 # nothing in either row: leave both as they are
    inv_d = 1.0 / ifelse(empty, 1.0, d′)
    c = ifelse(empty, 1.0, d * inv_d)
    return d′, δ * c, c, δv * inv_d
end

"""
    whitsm_order3!(ws, x, b, w, n, λ)

Whittaker-Henderson smoother with a 3rd-order divided-difference penalty: minimizes `Σ w (z - b)² + λ |D₃ z|²`. O(n),
allocation-free. Result clamped ≥ 0 in ws.z. Requires n ≥ 4 (caller guards this).

Solved as a least-squares problem, by rotating the n-3 rows of `√λ D₃` into the diagonal data rows `√w` (banded QR).
The normal equations `(W + λ D₃'D₃) z = W b` are never formed: points a few ms apart (the Q1 slices of a 2 Da ZT cycle)
make the entries of `λ D₃'D₃` ~1e18 times the data weights, and Float64 then loses the data.
"""
function whitsm_order3!(ws::WHWorkspace,
                        x::AbstractVector{Float32},
                        b::AbstractVector{Float32},
                        w::AbstractVector{Float32},
                        n::Int,
                        λ::Float32)
    # Finished rows of R: unit diagonal, off-diagonals r1-r3, right-hand side q
    r1 = ws.d1; r2 = ws.d2; r3 = ws.d3; q = ws.rhs; z = ws.z
    λ64 = Float64(λ)

    @inbounds begin
        # Penalty row j meets rows j to j+3 of R. Row j is then finished; the others are carried in locals: rows A, B, C
        # with weight d, off-diagonals a1, a2, b1 (later rows have not filled in yet) and right-hand side q.
        dA = Float64(w[1]); dB = Float64(w[2]); dC = Float64(w[3])
        qA = Float64(b[1]); qB = Float64(b[2]); qC = Float64(b[3])
        a1 = a2 = b1 = 0.0
        h0 = Float64(x[2]) - Float64(x[1])
        h1 = Float64(x[3]) - Float64(x[2])
        for j in 1:n-3
            h2 = Float64(x[j+3]) - Float64(x[j+2])
            h01 = h0 + h1; h12 = h1 + h2; h012 = h01 + h2
            # Row j of D₃ times its common denominator, which moves into the row's weight δ
            v0 = -h1 * h2 * h12
            v1 = h2 * h01 * h012
            v2 = -h0 * h12 * h012
            v3 = h0 * h1 * h01
            den = v3 * h2 * h12 * h012
            δ = λ64 / (den * den)

            dA, δ, c, s = rotate_row(dA, δ, v0)
            t1 = muladd(-v0, a1, v1); t2 = muladd(-v0, a2, v2); y = -v0 * qA
            r1[j] = muladd(c, a1, s * v1)
            r2[j] = muladd(c, a2, s * v2)
            r3[j] = s * v3
            q[j] = c * qA

            dB, δ, c, s = rotate_row(dB, δ, t1)
            a1 = muladd(c, b1, s * t2); a2 = s * v3
            v2 = muladd(-t1, b1, t2); v = muladd(-t1, qB, y)
            qA = muladd(c, qB, s * y)

            dC, δ, c, s = rotate_row(dC, δ, v2)
            b1 = s * v3
            y = muladd(-v2, qC, v)
            qB = muladd(c, qC, s * v)

            dD, _, c, s = rotate_row(Float64(w[j+3]), δ, v3)
            qC = muladd(c, Float64(b[j+3]), s * y)

            dA = dB; dB = dC; dC = dD
            h0 = h1; h1 = h2
        end

        # Back substitution, from the three rows still in locals
        z3 = qC
        z2 = muladd(-b1, z3, qB)
        z1 = muladd(-a2, z3, muladd(-a1, z2, qA))
        z[n] = max(Float32(z3), 0f0)
        z[n-1] = max(Float32(z2), 0f0)
        z[n-2] = max(Float32(z1), 0f0)
        for i in n-3:-1:1
            z0 = muladd(-r3[i], z3, muladd(-r2[i], z2, muladd(-r1[i], z1, q[i])))
            z[i] = max(Float32(z0), 0f0)
            z3 = z2; z2 = z1; z1 = z0
        end
    end
    return nothing
end
