# =============================================================================
# General nonsmooth term ψ₀ in the composite objective  F(x) = f(x) + ψ₀(x).
#
# The IS-MFD model subproblem (paper eq. (2)) is
#     min_d  max{ ∇f(x̃)ᵀd + ψ₀(x̃+d) − ψ₀(x̃),  c_i + ∇c_iᵀd − (c_i)_+ }  + (M/2)‖d‖²
# and the stationarity residual R1 is the prox-gradient mapping
#     R1 = ‖x − clamp( prox_{λ₀ ψ₀}(x − wgrad), ℓ, u )‖,   wgrad = λ₀∇f + Jᵀλ.
#
# This file defines an abstract ψ₀ interface so any future structured term can be
# plugged in. `NoPsi0` reproduces the previous behaviour EXACTLY (ψ₀ ≡ 0 beyond
# the box indicator). `L1Psi0(α)` implements ψ₀(x) = α‖x‖₁ (Boob et al. QCQP).
#
# To add a new ψ₀, implement three methods:
#   psi0_value(ψ, x)            -> Float64                 (the value ψ₀(x))
#   psi0_prox(ψ, v, t)          -> vector                  (prox of t·ψ₀ at v)
#   psi0_clarabel(ψ, x)         -> nothing | NamedTuple     (subproblem epigraph)
# =============================================================================

using SparseArrays

abstract type AbstractPsi0 end

"No explicit nonsmooth term: F(x) = f(x) (+ box indicator). Previous behaviour."
struct NoPsi0 <: AbstractPsi0 end

"ψ₀(x) = α‖x‖₁."
struct L1Psi0 <: AbstractPsi0
    α::Float64
end

# --- value ψ₀(x) -------------------------------------------------------------
psi0_value(::NoPsi0, x::AbstractVector) = 0.0
psi0_value(ψ::L1Psi0, x::AbstractVector) = ψ.α * sum(abs, x)

# --- prox of (t·ψ₀):  argmin_z (1/2)‖z−v‖² + t·ψ₀(z) -------------------------
# Used inside the stationarity residual. For NoPsi0 it is the identity, so the
# residual reduces to the previous projected-gradient mapping bit-for-bit.
psi0_prox(::NoPsi0, v::AbstractVector, t::Real) = v
function psi0_prox(ψ::L1Psi0, v::AbstractVector, t::Real)
    τ = ψ.α * t                                   # soft-threshold level
    return sign.(v) .* max.(abs.(v) .- τ, 0.0)
end

# --- Clarabel subproblem epigraph contribution ------------------------------
# The objective max-row of the subproblem is
#     ∇f'd + ψ₀(x+d) − ψ₀(x) ≤ t.
# Return `nothing` to leave the row unchanged (NoPsi0). Otherwise return a
# NamedTuple describing auxiliary variables `u ∈ R^{nextra}` and how to rewrite
# the objective row plus the extra cone rows, all in Clarabel's `A z ≤ b`
# (nonnegative-cone) form over the stacked variable `z = [d; t; u]`:
#   nextra    :: Int               number of auxiliary variables u
#   obj_u     :: Vector            coefficients of u in the (rewritten) obj row
#   obj_const :: Float64           RHS constant added to the obj row (= ψ₀(x))
#   Ad        :: AbstractMatrix    (k×n)        extra-row coefficients on d
#   Au        :: AbstractMatrix    (k×nextra)   extra-row coefficients on u
#   b         :: Vector            (k)          extra-row right-hand sides
psi0_clarabel(::NoPsi0, x::AbstractVector) = nothing
function psi0_clarabel(ψ::L1Psi0, x::AbstractVector)
    n = length(x)
    Id = spdiagm(0 => ones(n))   # sparse identity -- no dense n×n allocation; vcat below stays sparse
    # Rewrite obj row  ∇f'd + α·1ᵀu ≤ t + α‖x‖₁,  with  u_j ≥ |x_j + d_j|:
    #   d_j − u_j ≤ −x_j      (u_j ≥  x_j + d_j)
    #  −d_j − u_j ≤  x_j      (u_j ≥ −(x_j + d_j))
    return (
        nextra    = n,
        obj_u     = fill(ψ.α, n),
        obj_const = ψ.α * sum(abs, x),
        Ad        = vcat(Id, -Id),
        Au        = vcat(-Id, -Id),
        b         = vcat(-x, x),
    )
end
