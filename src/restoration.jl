using SparseArrays
using Clarabel
using Convex
using SCS
using LinearAlgebra

"""
    AbstractRestorationSolver

Base type for restoration phase solvers in Step 3 of the IS-MFD algorithm.
"""
abstract type AbstractRestorationSolver end

"""
    solve_restoration(solver, x, tau_func, tau_jac, θ, κ)

Compute the restoration step s of Step 3.

The caller passes the problem's constraints already stacked into the single
residual whose positive part measures infeasibility,

    τ(x) = [  cI(x);
              cE(x);
             -cE(x) ]      (`tau_func`, with Jacobian `tau_jac`)

so that the restoration merit is

    Φ(x) = (1/2) ||τ(x)_+||^2 = (1/2)( ||cI_+(x)||^2 + ||cE(x)||^2 ).

Writing everything in terms of τ, the step must satisfy

    ||s||                  <= θ ||τ(x)_+||
    (1/2)||τ(x+s)_+||^2    <= (1/2)||τ(x)_+||^2 - κ ||J_+^T τ(x)_+||^2

where J_+ collects the rows of `tau_jac(x)` belonging to violated constraints.
Everything below therefore speaks of τ only: the inequality/equality split has
already been folded in by the caller, and an equality shows up as the two rows
cE and -cE, exactly one of which is violated when cE != 0.
"""
function solve_restoration end

# --- Helper functions -----------------------------------------------------------

@inline positive_part(v) = max.(v, 0.0)

const RESTORATION_LAST_INFO = Ref((called=false, steps=0, success=true))

function record_restoration_info!(; steps::Int, success::Bool)
    RESTORATION_LAST_INFO[] = (called=true, steps=steps, success=success)
    return RESTORATION_LAST_INFO[]
end

last_restoration_info() = RESTORATION_LAST_INFO[]

@inline function restoration_merit(raw_residual::AbstractVector)
    r_plus = positive_part(raw_residual)
    return 0.5 * sum(r_plus .^ 2)
end

"""
    GaussNewtonSolver

Composite regularized Gauss--Newton reduction on the SQUARED violation
υ(x) = ½‖c⁺(x)‖₂² (paper Sec. "Squared-Violation Reduction Mechanisms").
Trial point for parameter α:

    y⁺(y⁰; α) = argmin_{ℓ ≤ y ≤ u}  ½‖c⁺(y⁰; y)‖₂² + (α/2)‖y − y⁰‖₂²,

where c⁺(y⁰; y) is the linearized violation vector (positive part INSIDE the
model; equalities enter unclipped via the [cI; cE; −cE] residual convention).
The common line search accepts the smallest α ∈ {α₀, qα₀, q²α₀, …} whose
trial point satisfies BOTH
  (decrease)      υ(y⁺) ≤ υ(y⁰) − (σα/2)‖y⁺ − y⁰‖₂²
  (displacement)  ‖y⁺ − y⁰‖₂ ≤ θ‖c⁺(y⁰)‖₂
and returns that single accepted point (one reduction step per call).

Field β is the paper's multiplier q (> 1); σ ∈ (0,1) is the decrease fraction.
"""
struct GaussNewtonSolver <: AbstractRestorationSolver
    max_iter::Int       # maximum number of α trials (line-search length)
    β::Float64          # α multiplier per rejection (paper: q > 1)
    α0::Float64         # initial regularization α₀
    σ::Float64          # decrease fraction σ ∈ (0, 1)
    verbose::Bool

    function GaussNewtonSolver(;
        max_iter::Int=100,
        β::Float64=2.0,
        α0::Float64=1e-3,
        σ::Float64=0.5,
        verbose::Bool=false
    )
        new(max_iter, β, α0, σ, verbose)
    end
end

function solve_restoration(
    solver::GaussNewtonSolver,
    x::AbstractVector,
    tau_func::Function,
    tau_jac::Function,
    θ::Float64,
    κ::Float64,
    nlp
)
    tau_x = tau_func(x)                       # τ(x) = [cI; cE; −cE]
    tau_x_plus = max.(tau_x, 0.0)
    current_val = 0.5 * sum(abs2, tau_x_plus)          # υ(y⁰)
    cplus_norm = norm(tau_x_plus)                      # = ‖c⁺(y⁰)‖₂ under [cI; cE; −cE]

    J = tau_jac(x)
    n = length(x)
    m = length(tau_x)
    lvar = nlp.meta.lvar
    uvar = nlp.meta.uvar

    α = solver.α0
    for it in 1:solver.max_iter
        # GN trial point: min ½‖(tau_x + J d)₊‖² + (α/2)‖d‖², s.t. ℓ ≤ x + d ≤ u.
        # Epigraph form r ≥ tau_x + J d, r ≥ 0 keeps the problem DCP-clean; at the
        # optimum r = (tau_x + J d)₊ because r only appears through ½‖r‖².
        d = Variable(n)
        r = Variable(m)

        obj = 0.5 * sumsquares(r) + (α / 2.0) * sumsquares(d)
        constr = Constraint[r >= tau_x + J * d, r >= 0]
        for i in 1:n
            if isfinite(lvar[i])
                push!(constr, x[i] + d[i] >= lvar[i])
            end
            if isfinite(uvar[i])
                push!(constr, x[i] + d[i] <= uvar[i])
            end
        end

        problem = minimize(obj, constr)
        Convex.solve!(problem, Clarabel.Optimizer; silent = !solver.verbose)

        # Convex.jl returns a scalar for 1-D variables (n == 1), a matrix otherwise.
        d_val = d.value isa Number ? [Float64(d.value)] : vec(d.value)
        x_new = clamp.(x .+ d_val, lvar, uvar)       # numerical safety only
        s = x_new .- x

        # Displacement test: ‖y⁺ − y⁰‖ ≤ θ‖c⁺(y⁰)‖.
        if norm(s) > θ * cplus_norm
            α *= solver.β
            continue
        end

        # Decrease test: υ(y⁺) ≤ υ(y⁰) − (σα/2)‖y⁺ − y⁰‖²
        # (with H = α(y⁰ − y⁺) this is exactly υ(y⁺) ≤ υ(y⁰) − (σ/2α)‖H‖²).
        tau_new_plus = max.(tau_func(x_new), 0.0)
        new_val = 0.5 * sum(abs2, tau_new_plus)
        if new_val <= current_val - (solver.σ * α / 2.0) * sum(abs2, s)
            record_restoration_info!(steps=it, success=true)
            return x_new
        end

        α *= solver.β
    end

    @warn "Line search failed in composite Gauss-Newton reduction; returning zero step."
    record_restoration_info!(steps=solver.max_iter, success=false)
    return x
end

"""
    ProximalGradientSolver

Scaled proximal-gradient / projected-gradient restoration solver.

This version:
- builds a scaled gradient direction for the restoration merit
- projects onto the variable bounds immediately
- uses the effective step after projection
- enforces sufficient decrease of the restoration merit
"""
struct ProximalGradientSolver <: AbstractRestorationSolver
    max_iter::Int
    β::Float64          # backtracking growth factor, should be > 1
    α0::Float64         # initial alpha
    σ::Float64          # sufficient decrease parameter in (0,1)
    tol::Float64        # stopping tol for phi(x)
    verbose::Bool

    function ProximalGradientSolver(;
        max_iter::Int = 100,
        β::Float64 = 2.0,
        α0::Float64 = 1e-3,
        σ::Float64 = 0.5,
        tol::Float64 = 1e-10,
        verbose::Bool = true,
    )
        @assert max_iter > 0
        @assert β > 1.0
        @assert α0 > 0.0
        @assert 0.0 < σ < 1.0
        @assert tol >= 0.0
        new(max_iter, β, α0, σ, tol, verbose)
    end
end


"""
    solve_restoration(
        solver::ProximalGradientSolver,
        x::AbstractVector,
        tau_func::Function,
        tau_jac::Function,
        θ::Float64,
        κ::Float64,
        nlp
    )

Proximal-gradient restoration step for
    φ(x) = 0.5 * ||τ(x)_+||^2 + I_[l,u](x).

Inputs
------
- `x`: current point
- `tau_func(x)`: returns the stacked residual τ(x) = [cI; cE; -cE]
- `tau_jac(x)`: returns Jacobian of g at x, size m x n
- `θ`: optional step-size cap parameter
- `κ`: currently unused here, kept only for interface compatibility
- `nlp`: must contain `nlp.meta.lvar`, `nlp.meta.uvar`

Returns
-------
- accepted restored point, or `x` if backtracking fails
"""
function solve_restoration(
    solver::ProximalGradientSolver,
    x::AbstractVector,
    tau_func::Function,
    tau_jac::Function,
    θ::Float64,
    κ::Float64,
    nlp,
)
    # Box bounds
    lvar = nlp.meta.lvar
    uvar = nlp.meta.uvar

    # Evaluate current merit φ(x) = 0.5||τ(x)_+||^2
    tau_x = tau_func(x)
    tau_x_plus = max.(tau_x, 0.0)
    phi_x = 0.5 * sum(abs2, tau_x_plus)

    # Already sufficiently feasible
    #if phi_x <= solver.tol
    #    return x
    #end

    # Compute gradient of ν(x)=0.5||τ(x)_+||²:
    # ∇ν(x) = J(x)' * τ(x)_+
    J = tau_jac(x)
    grad_nu = J' * tau_x_plus

    # If the PG residual is tiny, return x
    #if norm(grad_nu) <= solver.tol
    #    return x
    #end

    α = solver.α0

    for it in 1:solver.max_iter
        # Standard projected gradient / proximal-gradient step
        x_new = clamp.(x .- (1.0 / α) .* grad_nu, lvar, uvar)
        s = x_new - x
        H = α .* (x .- x_new)   # H_α(x)

        # If step is numerically zero, return x
        #if norm(s) <= solver.tol
        #    return x
        #end

        # Optional safeguard: keep the step controlled
        # You can delete this block if you do not want the θ-condition in the code.
        if norm(s) > θ * max(norm(tau_x_plus), 1e-16)
            α *= solver.β
            continue
        end

        # Evaluate new merit
        tau_new = tau_func(x_new)
        tau_new_plus = max.(tau_new, 0.0)
        phi_new = 0.5 * sum(abs2, tau_new_plus)

        # Backtracking sufficient decrease:
        # φ(x⁺) ≤ φ(x) - σ/(2α) * ||H_α(x)||²
        rhs = phi_x - (solver.σ / (2.0 * α)) * norm(H)^2

        if phi_new <= rhs
            if solver.verbose
                #@info "RestDbg: α=$α   ||H||=$(norm(H))"
            end
            record_restoration_info!(steps=it, success=true)
            return x_new
        end

        α *= solver.β
    end

    @warn "Backtracking failed in ProximalGradient restoration; returning x."
    record_restoration_info!(steps=solver.max_iter, success=false)
    return x
end
"""
    ProxLinearSolver

Prox-linear restoration method using Clarabel to solve the proximal subproblem:

    min_{x, ℓ ≤ x ≤ u}  ||(g(xk) + J(xk)(x - xk))_+||_2 + (α/2)||x - xk||_2^2

with backtracking on α (scaled by `β`) to enforce the step-size bound and decrease.
"""
struct ProxLinearSolver <: AbstractRestorationSolver
    max_iter::Int
    β::Float64          # α multiplier per rejection (paper: q > 1)
    α0::Float64         # initial regularization α₀
    σ::Float64          # decrease fraction σ ∈ (0, 1); common line search across PG/GN/PL
    verbose::Bool

    function ProxLinearSolver(; max_iter::Int=100, β::Float64=2.0,
                              α0::Float64=1e-3, σ::Float64=0.5,
                              verbose::Bool=false)
        @assert 0.0 < σ < 1.0
        new(max_iter, β, α0, σ, verbose)
    end
end

function solve_restoration(
    solver::ProxLinearSolver,
    x::AbstractVector,
    tau_func::Function,
    tau_jac::Function,
    θ::Float64,
    κ::Float64,
    nlp,
)
    tau_x = tau_func(x)
    tau_x_plus = max.(tau_x, 0.0)
    current_val = sqrt(sum(tau_x_plus .^ 2))

    J = tau_jac(x)

    n = length(x)

    lvar = nlp.meta.lvar
    uvar = nlp.meta.uvar

    α = solver.α0
    for it in 1:solver.max_iter
        # min_d ||max(τ(x) + J d, 0)||_2 + (α/2)||d||_2^2
        # s.t.  lvar <= x + d <= uvar

        d = Variable(n)

        linearized = tau_x + J * d
        pos_part = pos(linearized)

        obj = norm(pos_part, 2) + (α / 2.0) * square(norm(d, 2))

        # Build constraints: lvar <= x + d <= uvar (element-wise)
        constr = Constraint[]
        for i in 1:n
            if isfinite(lvar[i])
                push!(constr, x[i] + d[i] >= lvar[i])
            end
            if isfinite(uvar[i])
                push!(constr, x[i] + d[i] <= uvar[i])
            end
        end

        problem = minimize(obj, constr)

        #Convex.solve!(problem, Clarabel.Optimizer)
        Convex.solve!(problem, Clarabel.Optimizer; silent = !solver.verbose)

        x_new_val = copy(x)
        # Convex.jl returns a scalar for 1-D variables (n == 1), a matrix otherwise.
        d_val = d.value isa Number ? [Float64(d.value)] : vec(d.value)
        x_new_val .+= d_val

        # Step size guard
        if norm(d_val) > θ * norm(tau_x_plus)
            α *= solver.β
            continue
        end

        # Decrease check (kept as you wrote it)
        tau_new = tau_func(x_new_val)
        tau_new_plus = max.(tau_new, 0.0)
        new_val = sqrt(sum(tau_new_plus .^ 2))

        # predicted by linearization
        pred = norm(max.(tau_x .+ J * d_val, 0.0))
        cur  = norm(tau_x_plus)

        H = α * d_val

        # Common line-search decrease test (shared with PG/GN):
        #   v(y+) <= v(y0) - (sigma/2alpha)*||H||^2, on the unsquared merit v = ||c+||_2.
        # sigma = 0.5 replaces the former hardcoded coefficient 0.5 (implicit sigma = 1).
        if new_val <= current_val - (solver.σ / (2.0 * α)) * norm(H)^2
            #@info "RestDbg: α=$α  ||d||=$(norm(d_val))  ||H||=$(norm(H))  cur=$cur  pred=$pred  act=$new_val  rhs=$rhs"
            record_restoration_info!(steps=it, success=true)
            return x_new_val
        end

        α *= solver.β
    end

    #@warn "Backtracking failed in Prox-Linear restoration; returning zero step."
    record_restoration_info!(steps=solver.max_iter, success=false)
    return x
end
