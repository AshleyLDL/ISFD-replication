using Printf
using LinearAlgebra

const LAMBDA0_KKT_TOL = 1e-12
const STAT_FLOOR = 1e-300
# Thresholds for the warm-start M carry (the paper's setup section).
# Hard-coded, not solver kwargs: the rule is part of the algorithm, not a
# tuning surface.
const TR_ETA_LOW = 0.1      # ρ below this -> model overshoot -> tighten M
const TR_ETA_HIGH = 0.9     # ρ above this -> good model -> loosen M
const TR_GROW = 2.0         # M̂_{k+1} = TR_GROW * M_k when tightening
const TR_SHRINK = 0.5       # M̂_{k+1} = max(M_lower, TR_SHRINK * M_k) when loosening
const PRINT_ITER_DETAILS = false
const PRINT_ITER_EVERY = 1
const SAVE_ITER_HISTORY = true

function safe_log10_reduction(initial, final; floor=STAT_FLOOR)
    if !isfinite(initial) || !isfinite(final)
        return NaN
    end
    return log10(max(initial, floor) / max(final, floor))
end

function finite_min_or_inf(v)
    finite_values = [x for x in v if isfinite(x)]
    return isempty(finite_values) ? Inf : minimum(finite_values)
end

function finite_median_or_nan(v)
    finite_values = sort([x for x in v if isfinite(x)])
    n = length(finite_values)
    if n == 0
        return NaN
    elseif isodd(n)
        return finite_values[(n + 1) ÷ 2]
    else
        return 0.5 * (finite_values[n ÷ 2] + finite_values[n ÷ 2 + 1])
    end
end

function count_increases(v)
    length(v) < 2 && return 0
    count = 0
    for i in 1:(length(v) - 1)
        if isfinite(v[i]) && isfinite(v[i + 1]) && v[i + 1] > v[i]
            count += 1
        end
    end
    return count
end

function safe_ratio(num, denom; floor=STAT_FLOOR)
    if !isfinite(num) || !isfinite(denom)
        return NaN
    end
    return num / max(denom, floor)
end

"""
    ISFDSolver

Infeasible Sequential Method for Feasible Descent (IS-MFD).

Notation (matching the paper):

    cI(x) <= 0    inequality constraints   (`cI_vals`, Jacobian `JI`)
    cE(x)  = 0    equality constraints     (`cE_vals`, Jacobian `JE`)
    l <= x <= u   variable bounds
    F = f + psi0  smooth objective plus the simple convex term

Multipliers follow the same convention: the Fritz-John triple is
(lambda0, lambdaI, lambdaE) -- `λ0`, `λI`, `λE` in the code -- normalized by
kappa = 1 + ||lambdaE||_1 and reported in the history as `lambda0_bar`, `lambdaI_bar`,
`lambdaE_bar`. KKT multipliers are lambdaI/lambda0 and lambdaE/lambda0.

Step 1 solves the model subproblem in cI together with the tangential equality
condition JE(x) d = 0; Step 3 and the acceptance tests use the stacked
feasibility vector

    c(x) = [cI_+(x); cE(x)].
"""
mutable struct ISFDSolver{T, S<:AbstractSubproblemSolver, R<:AbstractReductionSolver}
    nlp::AbstractNLPModel{T, Vector{T}}
    subproblem_solver::S
    reduction_solver::R
    M_lower::Float64
    M_upper::Union{Float64, Nothing}
    β::Float64
    θ::Float64
    τ::Float64
    γτ::Float64
    ε::Float64
    eps_feas::Float64
    eps_stat::Float64
    max_iter::Int
    time_limit_seconds::Float64
    verbose::Bool
    M_prev::Float64
    adaptive_M::Bool
    termination::Symbol
    print_iter_details::Bool
    psi0::AbstractPsi0
    slack_abs::Float64
    slack_rel::Float64
    feas_slack::Float64
    rho_last::Float64   # ratio ρ_k of the latest accepted step (NaN if pred_k not positive)
    feas_slack_quad::Float64
    third_test::Symbol
    c3_rel::Float64
    c3_abs::Float64
    second_order::Bool
    so_prev_λ0::Float64
    so_prev_λI::Vector{T}
    so_prev_λE::Vector{T}
    so_have_prev::Bool
    eta_F::Float64
    eig_floor::Float64
    curvature_normalize::Symbol
    require_SO_better::Bool
    reselect_multipliers::Bool   # opt-in, REPORTING-ONLY: certify with the max-λ0̄ dual on the subproblem's dual optimal face
    stop_callback::Union{Nothing,Function}   # nothing = the built-in stopping test (see `termination`)

    function ISFDSolver(
        nlp::AbstractNLPModel{T, Vector{T}};
        subproblem_solver::S=ClarabelSolver(),
        reduction_solver::R=GaussNewtonSolver(),
        M_lower::Float64=1e-6,
        M_upper::Union{Float64, Nothing}=nothing,
        β::Float64=0.05,
        θ::Float64=500.0,
        τ::Float64=1.0,
        γτ::Float64=2.0,
        ε::Float64=1e-5,
        eps_feas::Union{Float64, Nothing}=nothing,
        eps_stat::Union{Float64, Nothing}=nothing,
        ε_feas::Union{Float64, Nothing}=nothing,
        ε_stat::Union{Float64, Nothing}=nothing,
        # ASCII aliases for the unicode kwargs (identical meaning; if both
        # spellings are passed, the ASCII name wins)
        beta::Union{Float64, Nothing}=nothing,
        theta::Union{Float64, Nothing}=nothing,
        tau::Union{Float64, Nothing}=nothing,
        gamma_tau::Union{Float64, Nothing}=nothing,
        epsilon::Union{Float64, Nothing}=nothing,
        max_iter::Int=1000,
        time_limit_seconds::Float64=Inf,
        verbose::Bool=false,
        adaptive_M::Bool=true,
        termination::Symbol=:fj,
        print_iter_details::Bool=PRINT_ITER_DETAILS,
        psi0::AbstractPsi0=NoPsi0(),
        slack_abs::Float64=1e-6,                 # acceptance slack = slack_abs + slack_rel*(1+|F|)
        slack_rel::Float64=0.0,                  # default (1e-6, 0) == previous fixed 1e-6 behavior
        # feas_slack: (5b) tolerance, accept cI_new <= cI_plus + feas_slack.
        # Absorbs subproblem solve error on large unscaled constraints.
        # CUTEst campaign: 0 (exact test). QCQP campaign: 1e-7 for
        # cross-platform robustness at n >= 3000; the pass/fail outcomes do
        # not depend on it (scripts/qcqp/README.md).
        feas_slack::Float64=1e-7,
        # feas_slack_quad: quadratic (5b) tolerance, accept
        # cI_new <= cI_plus + feas_slack + feas_slack_quad*||d||^2.
        # A linearized step overshoots a curved constraint by (L/2)||d||^2,
        # so c*||d||^2 absorbs it at every step scale while vanishing as
        # d -> 0 (exact check restored asymptotically). 0 = off.
        feas_slack_quad::Float64=0.0,
        # third_test: :c3 = paper condition (5c),
        # ||h(x+d)|| <= ||cE(x)|| + (M/4τ)||d||^2 (default, Algorithm 1);
        # :merit = legacy merit-decrease surrogate (weaker).
        third_test::Symbol=:c3,
        c3_rel::Float64=0.0,                     # PROBE: extra RELATIVE (5c) tolerance c3_rel*(1+||cE(x)||), added on top of slack_abs. 0 = exact campaign behavior.
        c3_abs::Float64=-1.0,                    # PROBE: if >=0, REPLACES slack_abs in the (5c) test only ((5a) keeps slack_abs). -1 = shared slack_abs (campaign behavior).
        second_order::Bool=false,                # curvature-enhanced variant; false = the scalar-regularized formulation exactly.
        eta_F::Float64=1.0,                      # Armijo fraction in the SO decrease test F(x+d)<=F(x)-0.5*eta_F*d'Qd (1.0 matches the first-order condition)
        eig_floor::Float64=1e-8,                 # raise M until λ_min(M I + B) >= eig_floor so the second-order QP stays convex
        curvature_normalize::Symbol=:fritzjohn,  # B_k multipliers: :fritzjohn (λ0,λI,λE as returned, λ0+ΣλI=1) or :kkt (divide by λ0)
        require_SO_better::Bool=false,           # also require F(x+d_SO) <= F(x+d_L) before accepting the SO step
        # reselect_multipliers: opt-in, reporting-only (ClarabelSolver).
        # Re-picks the reported dual vector on the subproblem's dual
        # optimal face (stage 1: max lambda0; stage 2: min ||lambdaE||).
        # Changes only kkt_residual and the reported lambda0_bar/
        # lambdaI_bar/lambdaE_bar (and thereby the :kkt/:both stop); the
        # trajectory, FJ residual, acceptance and M updates are
        # bit-for-bit those of the original duals. Falls back to the
        # original duals if reselection fails.
        reselect_multipliers::Bool=false,
        # stop_callback: nothing (default) keeps the built-in stopping test
        # selected by `termination`. A function f replaces that test: at
        # every iteration f(state) is called with a NamedTuple describing the
        # trial point x^{k+1}, and the run stops when it returns `true`.
        # Fields: iter, x, lambda0_bar, lambdaI_bar, lambdaE_bar, kkt
        # (KKT residual), fj (normalized Fritz-John residual), feas
        # (||c^+(x)||_2), M, and native_stop (the built-in test's decision),
        # so `st -> st.native_stop || ...` extends the built-in rule.
        stop_callback::Union{Nothing,Function}=nothing
    ) where {T, S<:AbstractSubproblemSolver, R<:AbstractReductionSolver}
        @assert τ > 0.0
        @assert γτ > 1.0
        @assert time_limit_seconds > 0.0
        if !(termination in (:fj, :kkt, :both))
            throw(ArgumentError("termination must be :fj (normalized Fritz-John residual), :kkt (KKT residual), or :both (stop when BOTH are satisfied); got $(termination)."))
        end
        beta      === nothing || (β = beta)
        theta     === nothing || (θ = theta)
        tau       === nothing || (τ = tau)
        gamma_tau === nothing || (γτ = gamma_tau)
        epsilon   === nothing || (ε = epsilon)
        if !(third_test in (:c3, :merit))
            throw(ArgumentError("third_test must be :c3 (condition (5c)) or :merit (legacy merit surrogate); got $(third_test)."))
        end
        if eps_feas !== nothing && ε_feas !== nothing && eps_feas != ε_feas
            throw(ArgumentError("Specify only one feasibility tolerance: eps_feas or ε_feas."))
        end
        if eps_stat !== nothing && ε_stat !== nothing && eps_stat != ε_stat
            throw(ArgumentError("Specify only one stationarity tolerance: eps_stat or ε_stat."))
        end
        feas_tol = eps_feas !== nothing ? eps_feas : (ε_feas !== nothing ? ε_feas : ε)
        stat_tol = eps_stat !== nothing ? eps_stat : (ε_stat !== nothing ? ε_stat : ε)
        @assert feas_tol > 0.0
        @assert stat_tol > 0.0
        new{T, S, R}(
            nlp, subproblem_solver, reduction_solver,
            M_lower, M_upper, β, θ, τ, γτ, ε, feas_tol, stat_tol,
            max_iter, time_limit_seconds, verbose,
            2 * M_lower,
            adaptive_M, termination, print_iter_details,
            psi0, slack_abs, slack_rel, feas_slack, NaN,
            feas_slack_quad, third_test, c3_rel, c3_abs, second_order, 0.0, Vector{T}(), Vector{T}(), false,
            eta_F, eig_floor, curvature_normalize, require_SO_better,
            reselect_multipliers, stop_callback
        )
    end
end



# SODIAG: per-outer-iteration curvature diagnostics (curvature-enhanced variant).
# Each row = (iter, λ0_prev, λmin(B), λmax(B), ||B||_2, M_before, M_after_PD_lift).
const SODIAG = Dict{Symbol,Any}(:on => false, :iter => 0, :rows => Any[])
function reset_sodiag!(on::Bool=true)
    SODIAG[:on] = on; SODIAG[:iter] = 0; empty!(SODIAG[:rows])
    return nothing
end

# Composite objective  F(x) = f(x) + ψ₀(x)  used by the descent test (5a) and merit.
F_value(solver::ISFDSolver, x::AbstractVector; on_error::Symbol=:throw) =
    obj(solver.nlp, x) + psi0_value(solver.psi0, x)


# --- Variable-bound feasibility repair -----------------------------------------

"""
    repair_bounds(x, lvar, uvar)

Return a copy of `x` repaired to satisfy variable bounds.
"""
function repair_bounds(x::AbstractVector, lvar::AbstractVector, uvar::AbstractVector)
    x_new = copy(x)
    for j in eachindex(x_new, lvar, uvar)
        lj = lvar[j]
        uj = uvar[j]
        xj = x_new[j]

        if isnan(xj)
            if isfinite(lj) && isfinite(uj)
                x_new[j] = (lj + uj) / 2
            elseif isfinite(lj)
                x_new[j] = lj
            elseif isfinite(uj)
                x_new[j] = uj
            end
            continue
        end

        if isfinite(lj) && xj < lj
            if isfinite(uj)
                x_new[j] = (lj + uj) / 2
            else
                x_new[j] = lj
            end
        elseif isfinite(uj) && xj > uj
            if isfinite(lj)
                x_new[j] = (lj + uj) / 2
            else
                x_new[j] = uj
            end
        end
    end
    return x_new
end


# --- Constraint handling helpers ------------------------------------------------

@inline is_equality_bound(li, ui) = isfinite(li) && isfinite(ui) && (li == ui)

"""
    split_constraint_values(nlp, x; on_error=:throw)

Split general constraints into:
- inequalities cI(x) <= 0
- equalities   cE(x) = 0

Rules:
- if lcon[i] and ucon[i] are finite and equal, treat as equality:
      cE_i(x) = c_i(x) - ucon[i] = 0
- otherwise each finite upper/lower bound contributes one inequality:
      c_i(x) - ucon[i] <= 0
      lcon[i] - c_i(x) <= 0
"""
function split_constraint_values(
    nlp::AbstractNLPModel,
    x::AbstractVector;
    on_error::Symbol = :throw,
)
    c_vals = try
        cons(nlp, x)
    catch e
        if on_error === :inf
            lcon = nlp.meta.lcon
            ucon = nlp.meta.ucon
            m_g = 0
            m_h = 0
            for i in eachindex(lcon)
                if is_equality_bound(lcon[i], ucon[i])
                    m_h += 1
                else
                    if isfinite(ucon[i])
                        m_g += 1
                    end
                    if isfinite(lcon[i])
                        m_g += 1
                    end
                end
            end
            return fill(Inf, m_g), fill(Inf, m_h)
        end
        rethrow(e)
    end

    lcon = nlp.meta.lcon
    ucon = nlp.meta.ucon

    m_g = 0
    m_h = 0
    for i in eachindex(c_vals)
        if is_equality_bound(lcon[i], ucon[i])
            m_h += 1
        else
            if isfinite(ucon[i])
                m_g += 1
            end
            if isfinite(lcon[i])
                m_g += 1
            end
        end
    end

    cI_vals = similar(c_vals, m_g)
    cE_vals = similar(c_vals, m_h)

    ig = 1
    ih = 1
    for i in eachindex(c_vals)
        if is_equality_bound(lcon[i], ucon[i])
            cE_vals[ih] = c_vals[i] - ucon[i]
            ih += 1
        else
            if isfinite(ucon[i])
                cI_vals[ig] = c_vals[i] - ucon[i]
                ig += 1
            end
            if isfinite(lcon[i])
                cI_vals[ig] = lcon[i] - c_vals[i]
                ig += 1
            end
        end
    end

    return cI_vals, cE_vals
end

"""
    split_constraint_jacobian(nlp, x)

Return Jacobians corresponding to `split_constraint_values`:
- JI for inequalities
- JE for equalities
"""
function split_constraint_jacobian(nlp::AbstractNLPModel, x::AbstractVector)
    J = jac(nlp, x)
    lcon = nlp.meta.lcon
    ucon = nlp.meta.ucon

    m_g = 0
    m_h = 0
    for i in eachindex(lcon)
        if is_equality_bound(lcon[i], ucon[i])
            m_h += 1
        else
            if isfinite(ucon[i])
                m_g += 1
            end
            if isfinite(lcon[i])
                m_g += 1
            end
        end
    end

    T = eltype(J)
    JI = zeros(T, m_g, size(J, 2))
    JE = zeros(T, m_h, size(J, 2))

    ig = 1
    ih = 1
    for i in eachindex(lcon)
        if is_equality_bound(lcon[i], ucon[i])
            JE[ih, :] = J[i, :]
            ih += 1
        else
            if isfinite(ucon[i])
                JI[ig, :] = J[i, :]
                ig += 1
            end
            if isfinite(lcon[i])
                JI[ig, :] = -J[i, :]
                ig += 1
            end
        end
    end

    return JI, JE
end

"""
    feasibility_vector(nlp, x; on_error=:throw)

Return the Step-3 acceptance vector
    c(x) = [cI_+(x); cE(x)].
"""
function feasibility_vector(
    nlp::AbstractNLPModel,
    x::AbstractVector;
    on_error::Symbol = :throw,
)
    cI_vals, cE_vals = split_constraint_values(nlp, x; on_error=on_error)
    return vcat(max.(cI_vals, 0.0), cE_vals)
end

"""
    feasibility_components(nlp, x; on_error=:throw)

Return the separate mixed-feasibility components
    (||cI_+(x)||, ||cE(x)||).
"""
function feasibility_components(
    nlp::AbstractNLPModel,
    x::AbstractVector;
    on_error::Symbol = :throw,
)
    cI_vals, cE_vals = split_constraint_values(nlp, x; on_error=on_error)
    return norm(max.(cI_vals, 0.0)), norm(cE_vals)
end

"""
    constraint_violation_norm(nlp, x; on_error=:throw)

Return `||c^+(x)||_2` for the mixed inequality/equality formulation used here,
namely `sqrt(||cI_+(x)||^2 + ||cE(x)||^2)`.
"""
function constraint_violation_norm(
    nlp::AbstractNLPModel,
    x::AbstractVector;
    on_error::Symbol = :throw,
)
    return norm(feasibility_vector(nlp, x; on_error=on_error))
end

"""
    merit_theta(nlp, x, τ; on_error=:throw)

Compute `Θ_τ(x) = F(x) + τ ||c^+(x)||_2`. Since generated iterates are kept
inside the variable bounds, the indicator term in `F(x) = f(x) + ψ₀(x)` is zero.
"""
function merit_theta(
    nlp::AbstractNLPModel,
    x::AbstractVector,
    τ::Float64;
    on_error::Symbol = :throw,
)
    return obj(nlp, x) + τ * constraint_violation_norm(nlp, x; on_error=on_error)
end

# ψ₀-aware merit:  Θ_τ(x) = F(x) + τ ||c^+(x)||_2  with F = f + ψ₀.
function merit_theta(
    solver::ISFDSolver,
    x::AbstractVector,
    τ::Float64;
    on_error::Symbol = :throw,
)
    return F_value(solver, x) + τ * constraint_violation_norm(solver.nlp, x; on_error=on_error)
end

"""
    reduction_residual(nlp, x; on_error=:throw)

Return the raw reduction residual
    τ(x) = [cI(x); cE(x); -cE(x)].

The reduction solver then applies positive-part internally, so
    (1/2)||τ(x)_+||^2 = (1/2)(||cI_+(x)||^2 + ||cE(x)||^2).
"""
function reduction_residual(
    nlp::AbstractNLPModel,
    x::AbstractVector;
    on_error::Symbol = :throw,
)
    cI_vals, cE_vals = split_constraint_values(nlp, x; on_error=on_error)
    return vcat(cI_vals, cE_vals, -cE_vals)
end

"""
    reduction_jacobian(nlp, x)

Return Jacobian of
    τ(x) = [cI(x); cE(x); -cE(x)].
"""
function reduction_jacobian(nlp::AbstractNLPModel, x::AbstractVector)
    JI, JE = split_constraint_jacobian(nlp, x)
    return vcat(JI, JE, -JE)
end


# --- Residuals ------------------------------------------------------------------

"""
    raw_residual(solver, x, λ0, λI, λE)

Compute, with g(x, λ0, λI, λE) = λ0∇f(x) + JI(x)'λI + JE(x)'λE,

    R1(x, λ0, λI, λE)
      = || x - clamp( prox_{λ0 ψ₀}( x - g ), ℓ, u ) ||_2

    R2(x, λI)
      = sum_i |λI_i * cI_i(x)|

    r(x, λ0, λI, λE) = max(R1, R2)

R2 is complementarity only. Neither ||cI_+(x)|| nor ||cE(x)|| enters r, so a
caller that needs a feasible point must test infeasibility against `eps_feas`
alongside this residual, as `solve!` does.

For `NoPsi0` the prox is the identity and R1 is the projected-gradient mapping

    R1 = || x - Pi_[ℓ,u](x - g) ||,

where Pi_[ℓ,u] is the projection onto the box. R1 is in general NOT equal to
dist_2(-g, N_[ℓ,u](x)): the projected step is truncated by the bounds while the
normal-cone distance is not, so R1 is the smaller of the two whenever a
coordinate is clipped. The two vanish at exactly the same points, which is what
the stopping test relies on.
"""
function raw_residual(
    solver::ISFDSolver,
    x::AbstractVector,
    λ0::Float64,
    λI::AbstractVector,
    λE::AbstractVector,
)
    R1, R2, r, _, _ = residual_components(solver, x, λ0, λI, λE)
    return r
end

function residual_components(
    solver::ISFDSolver,
    x::AbstractVector,
    λ0::Float64,
    λI::AbstractVector,
    λE::AbstractVector,
)
    nlp = solver.nlp

    grad_f_val = grad(nlp, x)   # genuine gradient for the criticality (no EMA in the success criterion)
    cI_vals, cE_vals = split_constraint_values(nlp, x)
    JI, JE = split_constraint_jacobian(nlp, x)

    weighted_grad = λ0 .* grad_f_val
    if !isempty(λI)
        weighted_grad .+= JI' * λI
    end
    if !isempty(λE)
        weighted_grad .+= JE' * λE
    end

    # Prox-gradient stationarity mapping for F = f + ψ₀ over the box:
    #   y = clamp( prox_{λ0 ψ₀}(x - wgrad), ℓ, u ),   R1 = ||x - y||.
    # For NoPsi0 the prox is the identity and this is the plain projected-
    # gradient mapping.
    y = clamp.(psi0_prox(solver.psi0, x .- weighted_grad, λ0), nlp.meta.lvar, nlp.meta.uvar)
    R1_vec = x .- y
    R1 = norm(R1_vec)

    # R2 = complementarity only, for every residual built on this routine.
    # An earlier version added the equality-feasibility term ||cE|| here for the
    # Fritz-John residual. It was dropped so that r matches the paper's
    # fixed-point residual: primal feasibility is owned by the separate eps_feas
    # tolerance and is tested alongside r rather than folded into it.
    comp_term = isempty(λI) ? zero(eltype(x)) : sum(abs.(λI .* cI_vals))
    R2 = comp_term

    return R1, R2, max(R1, R2), R1_vec, weighted_grad
end

"""
    normalize_fj_multipliers(λ0, λI, λE)

Normalize raw Step-1 subproblem multipliers after the subproblem solve by
`κ = 1 + ||λE||₁`. The raw multipliers are never fed back into Step 1; the
normalized multipliers are used for the Fritz-John-type residual and related
algorithmic tests. If there are no equality constraints, `κ = 1`.
"""
function normalize_fj_multipliers(
    λ0::Float64,
    λI::AbstractVector,
    λE::AbstractVector,
)
    if !isfinite(λ0) || any(!isfinite, λI) || any(!isfinite, λE)
        return (
            ok = false,
            reason = "nonfinite_step1_multiplier",
            kappa = NaN,
            λ0_bar = NaN,
            λI_bar = similar(λI, 0),
            λE_bar = similar(λE, 0),
        )
    end

    kappa = 1.0 + (isempty(λE) ? 0.0 : norm(λE, 1))   # 1-norm of the equality multipliers, as in the paper
    if !isfinite(kappa) || kappa < 1.0
        return (
            ok = false,
            reason = "invalid_fj_normalization",
            kappa = kappa,
            λ0_bar = NaN,
            λI_bar = similar(λI, 0),
            λE_bar = similar(λE, 0),
        )
    end

    return (
        ok = true,
        reason = "",
        kappa = kappa,
        λ0_bar = λ0 / kappa,
        λI_bar = λI ./ kappa,
        λE_bar = λE ./ kappa,
    )
end

"""
    normalized_fj_residual(solver, x, λ0, λI, λE)

Normalize the given multipliers by `κ = 1 + ||λE||₁` (`normalize_fj_multipliers`)
and evaluate `residual_components` at them, so the second term is

    R2 = sum_i |λI_bar_i * cI_i(x)|.

Dividing by κ removes the dependence on unbounded raw equality multipliers. At
an exact solution of the Step-1 subproblem the raw duals satisfy
`λ0 + ||λI||₁ = 1` with `λE` free in sign, so the normalized multipliers satisfy
`λ0_bar + ||λI_bar||₁ + ||λE_bar||₁ = 1`. The subproblem is solved to a finite
gap tolerance, so in practice both hold only to that accuracy, and the duals
passed in may instead be the reselected ones, whose face equations are relaxed
row by row.

This routine and `raw_residual` share the same underlying residual components.
`normalized_fj_residual` additionally normalizes the multipliers, returns the
components and the normalization data rather than just `r`, and rejects
non-finite multiplier inputs.
"""
function normalized_fj_residual(
    solver::ISFDSolver,
    x::AbstractVector,
    λ0::Float64,
    λI::AbstractVector,
    λE::AbstractVector,
)
    normalized = normalize_fj_multipliers(λ0, λI, λE)
    normalized.ok || error(normalized.reason)
    R1, R2, r, R1_vec, weighted_grad = residual_components(
        solver, x, normalized.λ0_bar, normalized.λI_bar, normalized.λE_bar,
    )
    return (;
        r = r,
        R1 = R1,
        R2 = R2,
        R1_vec = R1_vec,
        weighted_grad = weighted_grad,
        normalized...,
    )
end

"""
    compute_kkt_residual(solver, x, λ0, λI, λE)

Pure dual KKT residual. The (normalized) Fritz-John multipliers are divided by
λ0 to recover the true KKT multipliers yI = λI/λ0, yE = λE/λ0, and the residual
measures stationarity together with complementarity only:

    max( || x - Pi_[ℓ,u](x - g) ||,  Σ_i |yI_i cI_i(x)| ),   g = ∇f(x) + JI(x)'yI + JE(x)'yE,

with the same prox-gradient first term as `raw_residual` (it is that routine,
called at the KKT-scaled multipliers), not a distance to the normal cone.

Primal feasibility (||cI_+(x)|| and ||cE(x)||) is deliberately *excluded* -- it is
owned by the separate `eps_feas` tolerance, so callers must check feasibility
alongside this residual to certify a KKT point. Returns `+Inf` when λ0 collapses
(`λ0 <= LAMBDA0_KKT_TOL`), i.e. for a Fritz-John point that is not a genuine KKT
point.
"""
function compute_kkt_residual(
    solver::ISFDSolver,
    x::AbstractVector,
    λ0::Float64,
    λI::AbstractVector,
    λE::AbstractVector,
)
    if !isfinite(λ0) || λ0 <= LAMBDA0_KKT_TOL
        return Inf
    end

    # The rescaling conversion below is exact only when ψ0 is absent (or an
    # indicator, which is invariant under the 1/s weight the prox then
    # carries). A nonzero ψ0 would silently be certified as ψ0/s -- refuse
    # instead (outside the try, which maps errors to Inf).
    if obj_scale(solver.nlp) != 1.0 && !(solver.psi0 isa NoPsi0)
        error("compute_kkt_residual: objective rescaling (obj_scale = " *
              "$(obj_scale(solver.nlp))) combined with a nontrivial ψ0 would " *
              "misweight ψ0 by 1/s in the certificate; pass the unscaled model.")
    end

    try
        # If the solver was handed an objective-rescaled model, the multipliers
        # it produced certify s*f, not f. Undo it here so the reported residual
        # is the one of the problem as given: the Fritz-John weight on f is
        # λ0*s, hence yI = λI/(λ0*s) and the objective enters with weight 1/s
        # (grad of the scaled model is s*grad f).
        s = obj_scale(solver.nlp)
        yI = λI ./ (λ0 * s)
        yE = λE ./ (λ0 * s)
        r_kkt = raw_residual(solver, x, 1 / s, yI, yE)
        return isfinite(r_kkt) ? r_kkt : Inf
    catch
        return Inf
    end
end

function variable_bound_violation_inf(x::AbstractVector, lvar::AbstractVector, uvar::AbstractVector)
    violation = 0.0
    for j in eachindex(x, lvar, uvar)
        if isfinite(lvar[j])
            violation = max(violation, lvar[j] - x[j])
        end
        if isfinite(uvar[j])
            violation = max(violation, x[j] - uvar[j])
        end
    end
    return max(violation, 0.0)
end

function ipopt_like_kkt_components(
    solver::ISFDSolver,
    x::AbstractVector,
    λ0::Float64,
    λI::AbstractVector,
    λE::AbstractVector,
)
    if !isfinite(λ0) || λ0 <= LAMBDA0_KKT_TOL
        inf = Inf
        return (
            dual_infeas = inf,
            constraint_violation = inf,
            bound_violation = inf,
            complementarity = inf,
            overall = inf,
        )
    end

    nlp = solver.nlp
    try
        yI = λI ./ λ0
        yE = λE ./ λ0

        grad_lag = grad(nlp, x)
        cI_vals, cE_vals = split_constraint_values(nlp, x)
        JI, JE = split_constraint_jacobian(nlp, x)

        if !isempty(yI)
            grad_lag .+= JI' * yI
        end
        if !isempty(yE)
            grad_lag .+= JE' * yE
        end

        y = clamp.(x .- grad_lag, nlp.meta.lvar, nlp.meta.uvar)
        dual_infeas = norm(x .- y, Inf)
        constraint_violation = norm(vcat(max.(cI_vals, 0.0), cE_vals), Inf)
        bound_violation = variable_bound_violation_inf(x, nlp.meta.lvar, nlp.meta.uvar)
        complementarity = isempty(yI) ? 0.0 : norm(yI .* cI_vals, Inf)
        overall = max(dual_infeas, constraint_violation, bound_violation, complementarity)

        return (
            dual_infeas = dual_infeas,
            constraint_violation = constraint_violation,
            bound_violation = bound_violation,
            complementarity = complementarity,
            overall = overall,
        )
    catch
        inf = Inf
        return (
            dual_infeas = inf,
            constraint_violation = inf,
            bound_violation = inf,
            complementarity = inf,
            overall = inf,
        )
    end
end


# --- Step 1: choose M_k and solve subproblem ------------------------------------

"""
    find_M_and_solve_subproblem!(solver, x)

Backtrack on M_k until the Step-1 conditions hold.

Returns:
    (x_tilde, d, M, λ0, λI, λE, msg, resel)

where `resel` is `nothing` unless `solver.reselect_multipliers` is set, in
which case it is the reporting-only reselected dual certificate from
`reselect_max_lambda0` for the returned subproblem solve (`resel.ok == false`
means reselection fell back and the original duals stand).

Assumes the updated subproblem solver returns
    (x_new, d, λ0, λI, λE)
(plus a trailing `resel` element when called with `reselect = true`)
and supports the keyword
    JE = JE
for the tangential equality condition JE * d = 0.
"""
function find_M_and_solve_subproblem!(
    solver::ISFDSolver,
    x::AbstractVector
)
    nlp = solver.nlp

    grad_f_val = grad(nlp, x)
    step_grad = grad_f_val
    cI_vals, cE_vals = split_constraint_values(nlp, x)
    JI, JE = split_constraint_jacobian(nlp, x)

    cI_plus = max.(cI_vals, 0.0)

    lvar = nlp.meta.lvar
    uvar = nlp.meta.uvar

    # Choice of the starting M (larger M means shorter steps, since the step
    # length is ~1/M): warm-start from M_prev, which is carried across
    # iterations by the ratio update (see acceptance block). The
    # search only ever increases M from here, so every accepted step still
    # satisfies the sufficient-decrease / feasibility / merit tests.
    if solver.adaptive_M
        # Warm start of the Step-1 backtracking (paper, setup section):
        #   M_{k,0} = max(M_lower, M̂_k),
        # where M̂_k is the carry set by the carry rule below.
        M = max(solver.M_lower, solver.M_prev)
        if solver.M_upper !== nothing
            M = min(M, solver.M_upper)
        end
    else
        M = solver.M_lower
    end

    # Curvature-enhanced variant: the Lagrangian curvature B, built from the
    # PREVIOUS iteration's accepted multipliers, enters the MAIN subproblem
    # (Q = M·I + B).  The warm-start M is floored so Q - eig_floor*I is PSD; the
    # backtracking doublings below only add convexity.  With no stored
    # multipliers yet (first iteration, or hess unavailable), B = nothing and
    # the subproblem is the scalar-regularized one.
    B_prev = nothing
    if solver.second_order && solver.so_have_prev
        B_prev = build_lagrangian_hessian(nlp, x, solver.so_prev_λ0,
                                          solver.so_prev_λI, solver.so_prev_λE;
                                          normalize = solver.curvature_normalize)
        if B_prev !== nothing
            Bmat = Symmetric(Matrix(B_prev))
            λminB = eigmin(Bmat)
            # SODIAG: record the curvature model's conditioning BEFORE M lifts it PD.
            if SODIAG[:on] && length(SODIAG[:rows]) < 200000
                ev = eigen(Bmat).values
                push!(SODIAG[:rows], (SODIAG[:iter], solver.so_prev_λ0,
                      minimum(ev), maximum(ev), opnorm(Bmat), M, max(M, solver.eig_floor - λminB)))
            end
            M = max(M, solver.eig_floor - λminB)
        end
    end
    SODIAG[:on] && (SODIAG[:iter] += 1)

    d = zeros(eltype(x), length(x))
    x_tilde = copy(x)
    λ0 = 1.0
    λI = zeros(eltype(x), length(cI_vals))
    λE = zeros(eltype(x), length(cE_vals))
    resel = nothing   # reporting-only reselected certificate (reselect_multipliers)

    for _ in 1:20
        sub_ret = solve_subproblem(
            solver.subproblem_solver,
            step_grad, cI_vals, JI, M,
            x, lvar, uvar;
            JE = isempty(cE_vals) ? nothing : JE,
            cE_vals = isempty(cE_vals) ? nothing : cE_vals,
            linearize_cE = false,
            psi0 = solver.psi0,
            B = B_prev,
            reselect = solver.reselect_multipliers,
        )
        x_tilde, d, λ0, λI, λE = sub_ret
        resel = length(sub_ret) >= 6 ? sub_ret[6] : nothing

        d_eff = x_tilde .- x

        try
            f_new = F_value(solver, x_tilde)
            f_curr = F_value(solver, x)

            d_norm_sq = dot(d_eff, d_eff)
            # Curvature-enhanced arm (second_order = true): the acceptance tests
            # (5a)/(5c) use the same quadratic d'Q_k(M)d = d'B_k d + M||d||^2 as
            # the regularized subproblem, with B_k = 0 when no previous-iteration
            # curvature is available; test (5b) is unchanged. Q_k(M) >= 1e-8 I
            # via the eigenvalue floor on the warm-start M, so the term is
            # nonnegative. The scalar arm keeps the original expressions
            # verbatim: the branches are algebraically equal there but round
            # differently, and each campaign must reproduce bit-for-bit under
            # its own arm.
            quad_term = M * d_norm_sq
            if B_prev !== nothing
                quad_term = dot(d_eff, B_prev * d_eff) + M * d_norm_sq
            end
            dec_slack = solver.slack_abs + solver.slack_rel * (1 + abs(f_curr))
            decrease_satisfied = solver.second_order ?
                (f_new - f_curr) <= -quad_term / 2 + dec_slack :
                (f_new - f_curr) <= -(M / 2) * d_norm_sq + dec_slack

            if abs(f_new - f_curr) > 0 &&
               (abs(f_new) + abs(f_curr)) / abs(f_new - f_curr) > 1e12
                decrease_satisfied = true
            end

            # Step-1 feasibility check only for inequalities, matching condition (5b).
            # A small tolerance absorbs the O(||d||^2) curvature overshoot at tightly-active
            # constraints (the linearized step is slightly infeasible); without it, exact
            # cI_new<=0 forces a pointless M-blowup. feas_slack=0 recovers the old exact check.
            cI_new, h_new = split_constraint_values(nlp, x_tilde; on_error=:inf)
            feas_tol_step = solver.feas_slack + solver.feas_slack_quad * d_norm_sq
            feasibility_satisfied = all(cI_new .<= cI_plus .+ feas_tol_step)

            # Third acceptance test. :c3 (default) = the paper's condition (5c) literally:
            #   ||c_E(x+d)||_2 <= ||c_E(x)||_2 + (M/(4τ))||d||^2  (vacuous without equalities).
            # :merit = the legacy surrogate Θτ(x+d) <= Θτ(x) - (M/4)||d||^2, which is implied
            # by (5a)&(5b)&(5c) but strictly weaker on equality-constrained problems.
            if solver.third_test === :c3
                h_norm_curr = isempty(cE_vals) ? 0.0 : norm(cE_vals)
                h_norm_new  = isempty(h_new)  ? 0.0 : norm(h_new)
                c3_slack = (solver.c3_abs >= 0.0 ? solver.c3_abs : solver.slack_abs) +
                           (solver.slack_rel + solver.c3_rel) * (1 + h_norm_curr)
                merit_satisfied = solver.second_order ?
                    h_norm_new <= h_norm_curr + quad_term / (4 * solver.τ) + c3_slack :
                    h_norm_new <= h_norm_curr + (M / (4 * solver.τ)) * d_norm_sq + c3_slack
            else
                theta_curr = merit_theta(solver, x, solver.τ; on_error=:inf)
                theta_new = merit_theta(solver, x_tilde, solver.τ; on_error=:inf)
                mer_slack = solver.slack_abs + solver.slack_rel * (1 + abs(theta_curr))
                merit_satisfied = theta_new <= theta_curr - (M / 4) * d_norm_sq + mer_slack
            end

            if M > 1e8
                feasibility_satisfied = all(cI_new .<= cI_plus .+ 1e-6)
            end
            if solver.verbose
                @info "M=$M, dec=$decrease_satisfied, feas=$feasibility_satisfied, merit=$merit_satisfied, τ=$(solver.τ), norm(d)=$(norm(d_eff))"
            end


            if decrease_satisfied && feasibility_satisfied && merit_satisfied
                # Carry M to the next iteration via the ratio of actual to
                # predicted decrease.  This only sets the *warm start* M_prev;
                # it never relaxes the acceptance tests above or M_lower below.
                if solver.adaptive_M
                    # Ratio of actual to predicted decrease (paper, setup section):
                    #   pred_k = -( ∇f(x̃ᵏ)ᵀdᵏ + ψ₀(x^{k+1}) - ψ₀(x̃ᵏ) ),
                    #   ρ_k    = ( F(x̃ᵏ) - F(x^{k+1}) ) / pred_k,  F = f + ψ₀.
                    # The carry M̂_{k+1} is applied in solve! once q_k (whether the
                    # feasibility-reduction step is invoked at Step 3) is known:
                    #   M̂_{k+1} = 2 M_k                    if ρ_k < 0.1,
                    #   M̂_{k+1} = max(M_lower, M_k / 2)    if ρ_k ≥ 0.9 and q_k = 0,
                    #   M̂_{k+1} = M_k                      otherwise.
                    pred = -(dot(grad_f_val, d_eff)
                             + psi0_value(solver.psi0, x_tilde) - psi0_value(solver.psi0, x))
                    solver.rho_last = pred > 1e-14 ? (f_curr - f_new) / pred : NaN
                    solver.M_prev = M
                end
                # Curvature-enhanced variant: remember the accepted subproblem's
                # multipliers; the next iteration builds B_{k+1} from them
                # (stored only on acceptance; a warn-exit keeps the previous
                # estimates, so B is always formed from the most recent
                # accepted iteration).
                if solver.second_order
                    solver.so_prev_λ0 = λ0
                    solver.so_prev_λI = copy(λI)
                    solver.so_prev_λE = copy(λE)
                    solver.so_have_prev = true
                end
                return x_tilde, d_eff, M, λ0, λI, λE, "", resel
            end

        catch e
            if isa(e, DomainError)
                M = 2 * M
                if solver.M_upper !== nothing
                    M = min(M, solver.M_upper)
                end
                continue
            else
                rethrow(e)
            end
        end

        M = 2 * M
        if solver.M_upper !== nothing
            M = min(M, solver.M_upper)
            if M >= solver.M_upper
                break
            end
        end
    end

    if solver.verbose
        @error "Failed to find suitable M after maximum backtracking iterations"
    end
    if solver.adaptive_M
        M_cap = solver.M_upper === nothing ? 1e12 : solver.M_upper
        solver.M_prev = clamp(M, solver.M_lower, M_cap)   # struggled -> stay conservative
    end
    return x_tilde, d, M, λ0, λI, λE, "warn", resel
end

function update_tau_for_merit_acceptance!(
    solver::ISFDSolver,
    x_trial::AbstractVector,
    xbar_next::AbstractVector,
)
    nlp = solver.nlp

    theta_trial = merit_theta(solver, x_trial, solver.τ; on_error=:inf)
    theta_next = merit_theta(solver, xbar_next, solver.τ; on_error=:inf)
    tau_updates = 0

    if theta_next <= theta_trial
        return theta_trial, theta_next, tau_updates
    end

    f_trial = F_value(solver, x_trial)
    f_next = F_value(solver, xbar_next)
    infeas_trial = constraint_violation_norm(nlp, x_trial; on_error=:inf)
    infeas_next = constraint_violation_norm(nlp, xbar_next; on_error=:inf)

    if infeas_next >= infeas_trial
        if solver.verbose
            @warn "Cannot enforce Θτ(tilde_next) <= Θτ(trial) by increasing τ because reduction did not reduce infeasibility."
        end
        return theta_trial, theta_next, tau_updates
    end

    while theta_next > theta_trial && tau_updates < 1000
        solver.τ *= solver.γτ
        tau_updates += 1
        theta_trial = f_trial + solver.τ * infeas_trial
        theta_next = f_next + solver.τ * infeas_next
    end

    if theta_next > theta_trial && solver.verbose
        @warn "Adaptive τ update reached the iteration limit before satisfying merit acceptance."
    end

    return theta_trial, theta_next, tau_updates
end


# --- Diagnostics ----------------------------------------------------------------

function numeric_rank_qr(J; rtol::Float64 = 1e-10)
    m, n = size(J)
    if m == 0 || n == 0
        return 0
    end
    F = qr(J)
    d = abs.(diag(F.R))
    dmax = maximum(d; init=0.0)
    tol = rtol * max(dmax, 1.0)
    return count(>(tol), d)
end
function compute_r_components(
    solver::ISFDSolver,
    x::AbstractVector,
    λ0::Float64,
    λI::AbstractVector,
    λE::AbstractVector,
)
    return residual_components(solver, x, λ0, λI, λE)
end

function check_mu_fit(solver, x, λ0, λI; tol_active=1e-4)
    nlp = solver.nlp
    grad_f_val = grad(nlp, x)
    cI_vals, cE_vals = split_constraint_values(nlp, x)
    JI, JE = split_constraint_jacobian(nlp, x)

    lvar = nlp.meta.lvar
    uvar = nlp.meta.uvar

    F = findall(k -> x[k] > lvar[k] + tol_active &&
                     x[k] < uvar[k] - tol_active, eachindex(x))

    base = λ0 .* grad_f_val
    if !isempty(λI)
        base .+= JI' * λI
    end

    # Solve least squares on free variables:
    # JE[:,F]' * μ ≈ -base[F]
    A = Matrix(JE[:, F]')   # |F| × p
    b = -base[F]

    μ_ls = A \ b
    res = A * μ_ls - b

    println("free set F = ", F)
    println("size(A) = ", size(A))
    println("rank(A) = ", rank(A))
    println("LS residual norm = ", norm(res))
    println("μ_ls = ", μ_ls)

    return μ_ls, norm(res), F
end

# --- Main solver interface ------------------------------------------------------

"""
    solve!(solver::ISFDSolver)

Solve the optimization problem.

Returns a NamedTuple containing:
- x: Final solution
- f_val: Final objective value
- c_vals: Final original constraint values
- iterations: Number of iterations
- success: Whether convergence was achieved
- elapsed_time: Wall-clock runtime in seconds
- status: "SOLVED", "MAX_ITER", "TIME_LIMIT", or "ERROR"
- failure_reason: Empty on success, otherwise the stopping/failure reason
- history: Vector of iteration data
"""
function solve!(solver::ISFDSolver)
    nlp = solver.nlp
    start_time = time()

    # Paper-style initialization:
    # xbar = \tilde{x}^0, and choose x^0 in [l,u]
    xbar = clamp.(nlp.meta.x0, nlp.meta.lvar, nlp.meta.uvar)
    history = []

    elapsed() = time() - start_time

    function time_limit_result(x, iterations)
        elapsed_time = elapsed()
        if solver.verbose
            @warn "Wall-clock time limit ($(solver.time_limit_seconds)s) reached after $(elapsed_time)s"
        end
        return (
            x = x,
            f_val = obj(nlp, x),
            c_vals = cons(nlp, x),
            iterations = iterations,
            success = false,
            elapsed_time = elapsed_time,
            status = "TIME_LIMIT",
            failure_reason = "wall_clock_time_limit_exceeded",
            history = history,
        )
    end

    function failure_result(x, iterations, reason)
        if solver.verbose
            @error "Solver failure: $reason"
        end
        return (
            x = x,
            f_val = obj(nlp, x),
            c_vals = cons(nlp, x),
            iterations = iterations,
            success = false,
            elapsed_time = elapsed(),
            status = "ERROR",
            failure_reason = reason,
            history = history,
        )
    end

    lcon = nlp.meta.lcon
    ucon = nlp.meta.ucon
    has_equalities = any(is_equality_bound(lcon[i], ucon[i]) for i in eachindex(lcon))
    if has_equalities
        @warn "The problem has equality constraints; using mixed feasibility vector c(x) = [cI_+(x); cE(x)]."
    end

    fj_ever = false   # cumulative: FJ criterion ever satisfied (any iterate)
    kkt_ever = false  # cumulative: KKT criterion ever satisfied (any iterate)
    for k in 0:(solver.max_iter - 1)
        if elapsed() >= solver.time_limit_seconds
            return time_limit_result(xbar, k)
        end

        # ------------------------------------------------------------
        # Step 1: starting from \tilde{x}^k = xbar, compute trial point
        #          x_trial = x^{k+1} = \tilde{x}^k + d^k
        # ------------------------------------------------------------
        # Note: if the subproblem solver calls an external solver that hangs,
        # Julia cannot always interrupt it cleanly from this same thread.  In
        # that case, the wall-clock limit is enforced as soon as the call returns.
        x_trial, d, M_k, λ0, λI, λE, msg, resel = find_M_and_solve_subproblem!(solver, xbar)
        # solver.M_prev is now carried/updated inside find_M_and_solve_subproblem!
        # (warm-start carry); do not reset it here.

        if elapsed() >= solver.time_limit_seconds
            return time_limit_result(x_trial, k + 1)
        end

        # Paper-style termination should be checked at the trial point
        c_trial = feasibility_vector(nlp, x_trial; on_error = :inf)
        infeas_trial = norm(c_trial)
        cIplus_trial, cE_trial = feasibility_components(nlp, x_trial; on_error = :inf)
        raw_multiplier_check = normalize_fj_multipliers(λ0, λI, λE)
        if !raw_multiplier_check.ok
            return failure_result(x_trial, k + 1, raw_multiplier_check.reason)
        end

        r_raw_trial = raw_residual(solver, x_trial, λ0, λI, λE)
        nfj_trial = normalized_fj_residual(solver, x_trial, λ0, λI, λE)
        r_trial = nfj_trial.r
        R1_trial = nfj_trial.R1
        R2_trial = nfj_trial.R2
        theta_trial = merit_theta(nlp, x_trial, solver.τ; on_error = :inf)
        fj_measure_trial = max(r_trial, infeas_trial)
        kkt_residual_trial = compute_kkt_residual(
            solver,
            x_trial,
            nfj_trial.λ0_bar,
            nfj_trial.λI_bar,
            nfj_trial.λE_bar,
        )
        # Reporting-only max-λ0 reselection: when enabled and the dual-face
        # reselection succeeded, the CERTIFICATE -- kkt_residual (hence the
        # :kkt/:both certified stop) and the normalized multipliers stored in
        # history -- comes from the reselected duals. Everything algorithmic
        # (r_trial, acceptance, reduction trigger, M carry) stays on the
        # original Step-1 duals, so the trajectory is unchanged.
        nfj_report = nfj_trial
        if solver.reselect_multipliers && resel !== nothing && resel.ok
            try
                nfj_report = normalized_fj_residual(solver, x_trial, resel.λ0, resel.λI, resel.λE)
                kkt_residual_trial = compute_kkt_residual(
                    solver,
                    x_trial,
                    nfj_report.λ0_bar,
                    nfj_report.λI_bar,
                    nfj_report.λE_bar,
                )
            catch
                nfj_report = nfj_trial   # reselection must never break a run
            end
        end
        ipopt_kkt_trial = ipopt_like_kkt_components(
            solver,
            x_trial,
            nfj_trial.λ0_bar,
            nfj_trial.λI_bar,
            nfj_trial.λE_bar,
        )

        if solver.verbose
            @info "Iter $k trial: infeas=$(Printf.@sprintf("%.6e", infeas_trial)), " *
                  "||cI_+||=$(Printf.@sprintf("%.6e", cIplus_trial)), " *
                  "||cE||=$(Printf.@sprintf("%.6e", cE_trial)), " *
                  "r_nFJ=$(Printf.@sprintf("%.6e", r_trial)), " *
                  "κ=$(Printf.@sprintf("%.6e", nfj_trial.kappa)), " *
                  "R1=$(Printf.@sprintf("%.6e", R1_trial)), " *
                  "R2=$(Printf.@sprintf("%.6e", R2_trial)), " *
                  "Θ=$(Printf.@sprintf("%.6e", theta_trial)), " *
                  "τ=$(Printf.@sprintf("%.6e", solver.τ)), " *
                  "M=$(Printf.@sprintf("%.6e", M_k)), " *
                  "norm(d)=$(Printf.@sprintf("%.6e", norm(d)))"
        end

        # ------------------------------------------------------------
        # Step 2: terminate at x^{k+1} = x_trial
        #
        # The stationarity measure that drives termination depends on
        # solver.termination:
        #   :fj   -> normalized Fritz-John residual r_trial (default).
        #   :kkt  -> KKT residual kkt_residual_trial, which divides the
        #            multipliers by λ0 and is +Inf when λ0 collapses, so a
        #            Fritz-John point that is not a genuine KKT point will not
        #            satisfy this stop.
        #   :both -> stop only when BOTH the FJ and KKT criteria hold; the
        #            run keeps going until both are satisfied (or max_iter),
        #            so the per-iterate history lets callers recover, after the
        #            fact, whether each criterion was ever met individually.
        # ------------------------------------------------------------
        feas_ok = infeas_trial <= solver.eps_feas
        fj_stop = feas_ok && r_trial <= solver.eps_stat
        kkt_stop = feas_ok && kkt_residual_trial <= solver.eps_stat
        fj_ever = fj_ever || fj_stop
        kkt_ever = kkt_ever || kkt_stop
        if solver.termination === :both
            stop_now = fj_ever && kkt_ever   # both fired at some iterate (not necessarily same)
            success_status = "BOTH_success"
        elseif solver.termination === :kkt
            stop_now = kkt_stop
            success_status = "KKT_success"
        else
            stop_now = fj_stop
            success_status = "FJ_success"
        end
        if solver.stop_callback !== nothing
            stop_now = solver.stop_callback((
                iter = k + 1, x = x_trial,
                lambda0_bar = nfj_report.λ0_bar, lambdaI_bar = nfj_report.λI_bar, lambdaE_bar = nfj_report.λE_bar,
                kkt = kkt_residual_trial, fj = r_trial, feas = infeas_trial, M = M_k,
                native_stop = stop_now,
            )) === true
            success_status = "CALLBACK_stop"
        end
        if stop_now
            f_val = obj(nlp, x_trial)
            c_original = cons(nlp, x_trial)

            push!(history, (
                iter = k + 1,
                x_trial = copy(x_trial),
                x_tilde = copy(x_trial),
                fval_main = f_val,
                fval_tilde = f_val,
                f_trial = f_val,
                f_tilde = f_val,
                r_fj = r_trial,
                infeas_main = infeas_trial,
                infeas_tilde = infeas_trial,
                fj_measure = fj_measure_trial,
                kkt_residual = kkt_residual_trial,
                ipopt_dual_infeas = ipopt_kkt_trial.dual_infeas,
                ipopt_constraint_violation = ipopt_kkt_trial.constraint_violation,
                ipopt_bound_violation = ipopt_kkt_trial.bound_violation,
                ipopt_complementarity = ipopt_kkt_trial.complementarity,
                ipopt_overall_error = ipopt_kkt_trial.overall,
                lambda0 = nfj_trial.λ0_bar,
                dnorm = norm(d),
                M_k = M_k,
                infeas_trial = infeas_trial,
                cIplus_trial = cIplus_trial,
                cIplus_tilde = cIplus_trial,
                cE_trial = cE_trial,
                cE_tilde = cE_trial,
                r_trial = r_trial,
                r_tilde = r_trial,
                r_raw_trial = r_raw_trial,
                r_nFJ_trial = r_trial,
                R1_trial = R1_trial,
                R1_tilde = R1_trial,
                R2_trial = R2_trial,
                R2_tilde = R2_trial,
                lambda_kappa = nfj_trial.kappa,
                lambda0_raw = λ0,
                lambdaI_raw = copy(λI),
                lambdaE_raw = copy(λE),
                lambda0_bar = nfj_report.λ0_bar,
                lambdaI_bar = copy(nfj_report.λI_bar),
                lambdaE_bar = copy(nfj_report.λE_bar),
                theta_trial = theta_trial,
                theta_tilde = theta_trial,
                tau = solver.τ,
                tau_updates = 0,
                M = M_k,
                reduction_called = false,
                reduction_steps = 0,
                reduction_success = true,
                reduction_ratio = 1.0,
                accepted_without_reduction = true,
            ))

            if solver.print_iter_details && ((k + 1) % PRINT_ITER_EVERY == 0)
                @printf(
                    "%5d  f=% .3e  r=% .3e  infeas=% .3e  FJ=% .3e  KKT=% .3e  ip_du=% .3e  ip_pr=% .3e  ip_comp=% .3e  ip_err=% .3e  λ0=% .2e  ||d||=% .2e  rest=%s(%d)  ratio=% .2e\n",
                    k + 1,
                    f_val,
                    r_trial,
                    infeas_trial,
                    fj_measure_trial,
                    kkt_residual_trial,
                    ipopt_kkt_trial.dual_infeas,
                    ipopt_kkt_trial.constraint_violation,
                    ipopt_kkt_trial.complementarity,
                    ipopt_kkt_trial.overall,
                    nfj_trial.λ0_bar,
                    norm(d),
                    "no",
                    0,
                    1.0,
                )
            end

            if solver.verbose
                @info "Converged in $(k + 1) iterations."
            end

            return (
                x = x_trial,                 # terminal main-sequence point x^{k+1}
                f_val = f_val,
                c_vals = c_original,
                iterations = k + 1,
                success = true,
                elapsed_time = elapsed(),
                status = success_status,
                failure_reason = "",
                history = history,
            )
        end

        # ------------------------------------------------------------
        # Step 3: decide \tilde{x}^{k+1}
        # If infeasibility is small enough relative to the normalized
        # Fritz-John residual r_trial, accept x_trial;
        # otherwise run the feasibility-reduction step from x_trial.
        # ------------------------------------------------------------
        accepted_without_reduction = (infeas_trial <= solver.β * r_trial) && (msg != "warn")

        reduction_called = !accepted_without_reduction
        reduction_steps = 0
        reduction_success = true

        if accepted_without_reduction
            xbar_next = x_trial
        else
            # As with subproblem solves, this call may contain long inner work
            # that cannot always be interrupted from this thread; the limit is
            # checked immediately after it returns.
            xbar_next = solve_reduction(
                solver.reduction_solver,
                x_trial,
                x -> reduction_residual(nlp, x; on_error = :inf),
                x -> reduction_jacobian(nlp, x),
                solver.θ,
                nlp,
            )
            reduction_info = last_reduction_info()
            reduction_steps = reduction_info.steps
            reduction_success = reduction_info.success

            lvar = nlp.meta.lvar
            uvar = nlp.meta.uvar
            if any(xbar_next .< lvar) || any(xbar_next .> uvar)
                @warn "Reduction produced infeasible variable bounds; repairing."
                xbar_next = repair_bounds(xbar_next, lvar, uvar)
            end
        end

        if elapsed() >= solver.time_limit_seconds
            return time_limit_result(xbar_next, k + 1)
        end

        # History distinguishes:
        # - x_trial   = main-sequence point x^{k+1}
        # - xbar_next = accepted or post-reduction point \tilde{x}^{k+1}
        c_bar_next = feasibility_vector(nlp, xbar_next; on_error = :inf)
        infeas_bar_next = norm(c_bar_next)
        cIplus_bar_next, cE_bar_next = feasibility_components(nlp, xbar_next; on_error = :inf)
        f_bar_next = obj(nlp, xbar_next)
        nfj_bar_next = normalized_fj_residual(solver, xbar_next, λ0, λI, λE)
        r_bar_next = nfj_bar_next.r
        R1_bar_next = nfj_bar_next.R1
        R2_bar_next = nfj_bar_next.R2
        reduction_ratio = reduction_called ? safe_ratio(infeas_bar_next, infeas_trial) : 1.0
        τ_before_update = solver.τ
        theta_trial, theta_bar_next, tau_updates =
            update_tau_for_merit_acceptance!(solver, x_trial, xbar_next)

        # Warm-start carry M̂_{k+1} (paper, setup section). The
        # ratio ρ_k was computed at acceptance inside find_M_and_solve_subproblem!;
        # q_k = 1 iff the feasibility-reduction step was invoked at Step 3
        # (reduction_called). Shrinking is disabled on reduction iterations.
        if solver.adaptive_M
            ρq = solver.rho_last
            grow = !isnan(ρq) && ρq < TR_ETA_LOW
            shrink = !reduction_called && !isnan(ρq) && ρq >= TR_ETA_HIGH
            solver.M_prev = grow ? TR_GROW * M_k :
                            shrink ? max(solver.M_lower, M_k * TR_SHRINK) : M_k
        end

        push!(history, (
            iter = k + 1,
            x_trial = copy(x_trial),
            x_tilde = copy(xbar_next),
            fval_main = obj(nlp, x_trial),
            fval_tilde = f_bar_next,
            f_trial = obj(nlp, x_trial),
            f_tilde = f_bar_next,
            r_fj = r_trial,
            infeas_main = infeas_trial,
            infeas_tilde = infeas_bar_next,
            fj_measure = fj_measure_trial,
            kkt_residual = kkt_residual_trial,
            ipopt_dual_infeas = ipopt_kkt_trial.dual_infeas,
            ipopt_constraint_violation = ipopt_kkt_trial.constraint_violation,
            ipopt_bound_violation = ipopt_kkt_trial.bound_violation,
            ipopt_complementarity = ipopt_kkt_trial.complementarity,
            ipopt_overall_error = ipopt_kkt_trial.overall,
            lambda0 = nfj_trial.λ0_bar,
            dnorm = norm(d),
            M_k = M_k,
            infeas_trial = infeas_trial,
            cIplus_trial = cIplus_trial,
            cIplus_tilde = cIplus_bar_next,
            cE_trial = cE_trial,
            cE_tilde = cE_bar_next,
            r_trial = r_trial,
            r_tilde = r_bar_next,
            r_raw_trial = r_raw_trial,
            r_nFJ_trial = r_trial,
            R1_trial = R1_trial,
            R1_tilde = R1_bar_next,
            R2_trial = R2_trial,
            R2_tilde = R2_bar_next,
            lambda_kappa = nfj_trial.kappa,
            lambda0_raw = λ0,
            lambdaI_raw = copy(λI),
            lambdaE_raw = copy(λE),
            lambda0_bar = nfj_report.λ0_bar,
            lambdaI_bar = copy(nfj_report.λI_bar),
            lambdaE_bar = copy(nfj_report.λE_bar),
            theta_trial = theta_trial,
            theta_tilde = theta_bar_next,
            tau = solver.τ,
            tau_updates = tau_updates,
            M = M_k,
            reduction_called = reduction_called,
            reduction_steps = reduction_steps,
            reduction_success = reduction_success,
            reduction_ratio = reduction_ratio,
            accepted_without_reduction = accepted_without_reduction,
        ))

        if solver.print_iter_details && ((k + 1) % PRINT_ITER_EVERY == 0)
            @printf(
                "%5d  f=% .3e  r=% .3e  infeas=% .3e  FJ=% .3e  KKT=% .3e  ip_du=% .3e  ip_pr=% .3e  ip_comp=% .3e  ip_err=% .3e  λ0=% .2e  ||d||=% .2e  rest=%s(%d)  ratio=% .2e\n",
                k + 1,
                obj(nlp, x_trial),
                r_trial,
                infeas_trial,
                fj_measure_trial,
                kkt_residual_trial,
                ipopt_kkt_trial.dual_infeas,
                ipopt_kkt_trial.constraint_violation,
                ipopt_kkt_trial.complementarity,
                ipopt_kkt_trial.overall,
                nfj_trial.λ0_bar,
                norm(d),
                reduction_called ? "yes" : "no",
                reduction_steps,
                reduction_ratio,
            )
        end

        if solver.verbose
            @info "Iter $k update: accepted=$(accepted_without_reduction), " *
                  "||c(trial)||=$(Printf.@sprintf("%.6e", infeas_trial)), " *
                  "||c(tilde_next)||=$(Printf.@sprintf("%.6e", infeas_bar_next)), " *
                  "||cI_+(tilde_next)||=$(Printf.@sprintf("%.6e", cIplus_bar_next)), " *
                  "||h(tilde_next)||=$(Printf.@sprintf("%.6e", cE_bar_next)), " *
                  "r_nFJ_trial=$(Printf.@sprintf("%.6e", r_trial)), " *
                  "κ=$(Printf.@sprintf("%.6e", nfj_trial.kappa)), " *
                  "R1_tilde=$(Printf.@sprintf("%.6e", R1_bar_next)), " *
                  "R2_tilde=$(Printf.@sprintf("%.6e", R2_bar_next)), " *
                  "r_nFJ_tilde=$(Printf.@sprintf("%.6e", r_bar_next)), " *
                  "Θ_trial=$(Printf.@sprintf("%.6e", theta_trial)), " *
                  "Θ_tilde=$(Printf.@sprintf("%.6e", theta_bar_next)), " *
                  "τ=$(Printf.@sprintf("%.6e", solver.τ)), " *
                  "τ_updates=$tau_updates"
        end

        # next outer iteration starts from \tilde{x}^{k+1}
        xbar = xbar_next
    end

    if solver.verbose
        @warn "Maximum iterations ($(solver.max_iter)) reached"
    end

    return (
        x = xbar,
        f_val = obj(nlp, xbar),
        c_vals = cons(nlp, xbar),
        iterations = solver.max_iter,
        success = false,
        elapsed_time = elapsed(),
        status = "MAX_ITER",
        failure_reason = "maximum_iterations_reached",
        history = history,
    )
end
