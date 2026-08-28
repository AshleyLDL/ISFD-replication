# Solver-independent metrics, recomputed by the harness from (x, y) alone.
#
# Conventions (shared by every consumer):
#   * inequality rows are c_i(x) <= 0, equality rows c_i(x) = 0;
#   * y is a per-NLP-row multiplier vector in the Lagrangian
#         L(x, y) = f(x) + sum_i y_i c_i(x),
#     so KKT stationarity is 0 in grad f + J' y + N_box(x);
#   * ACT_TOL decides activity of inequalities and bounds;
#   * singular values below RANK_TOL * sigma_max count as zero.

using NLPModels, LinearAlgebra

const ACT_TOL  = 1e-6
const RANK_TOL = 1e-8

eq_mask(nlp)   = [nlp.meta.lcon[i] == nlp.meta.ucon[i] for i in 1:nlp.meta.ncon]

"Constraint values split as (g = ineq rows shifted to g <= 0, h = eq rows)."
function split_gh(nlp, x)
    cv = cons(nlp, x)
    m  = eq_mask(nlp)
    g  = [cv[i] - nlp.meta.ucon[i] for i in 1:nlp.meta.ncon if !m[i]]
    h  = [cv[i] - nlp.meta.ucon[i] for i in 1:nlp.meta.ncon if m[i]]
    return g, h
end

"Feasibility norm: || [max(g,0); h] ||_2 (bounds are enforced separately)."
function feas_norm(nlp, x)
    g, h = split_gh(nlp, x)
    return norm(vcat(max.(g, 0.0), h))
end

"""
Independently recomputed stationarity residual at (x, y):
projected-gradient form, which absorbs the box exactly and needs no bound
multipliers:  || x - clamp(x - (grad f + J' y), lvar, uvar) ||_Inf.
Also returns the complementarity residual max_i |y_i * c_i(x)| over
inequality rows.
"""
function stationarity_residual(nlp, x, y)
    gL = grad(nlp, x) .+ Matrix(jac(nlp, x))' * y
    r  = norm(x .- clamp.(x .- gL, nlp.meta.lvar, nlp.meta.uvar), Inf)
    m  = eq_mask(nlp)
    cv = cons(nlp, x)
    comp = 0.0
    for i in 1:nlp.meta.ncon
        m[i] && continue
        comp = max(comp, abs(y[i] * (cv[i] - nlp.meta.ucon[i])))
    end
    return r, comp
end

"""
Active constraint Jacobian at x: equality rows, inequality rows with
g_i(x) >= -ACT_TOL, and +-e_j for active box bounds. Returns
(rank, nullity = n - rank, positive singular values).
"""
function active_jacobian_info(nlp, x)
    J  = Matrix(jac(nlp, x))
    m  = eq_mask(nlp)
    cv = cons(nlp, x)
    rows = Vector{Vector{Float64}}()
    for i in 1:nlp.meta.ncon
        if m[i] || cv[i] - nlp.meta.ucon[i] >= -ACT_TOL
            push!(rows, J[i, :])
        end
    end
    n = nlp.meta.nvar
    for j in 1:n
        isfinite(nlp.meta.lvar[j]) && x[j] - nlp.meta.lvar[j] <= ACT_TOL &&
            push!(rows, -Matrix(I, n, n)[j, :])
        isfinite(nlp.meta.uvar[j]) && nlp.meta.uvar[j] - x[j] <= ACT_TOL &&
            push!(rows, Matrix(I, n, n)[j, :])
    end
    isempty(rows) && return (rank = 0, nullity = n, sigmas = Float64[])
    A = reduce(hcat, rows)'            # (#active rows) x n
    s = svdvals(Matrix(A))
    smax = maximum(s)
    pos  = smax == 0 ? Float64[] : [v for v in s if v > RANK_TOL * smax]
    (rank = length(pos), nullity = n - length(pos), sigmas = pos)
end

"""
Empirical feasibility-PL ratio at x for the merit nu(x) = 0.5 ||tau(x)||^2,
tau = [max(g,0); h]:
    rho(x) = || grad nu(x) ||^2 / || tau(x) ||^2 ,
grad nu = J_g' max(g,0) + J_h' h. Under a PL / error-bound condition rho is
bounded below near the feasible set; rho -> 0 detects its failure.
Returns NaN when || tau || = 0.
"""
function pl_ratio(nlp, x)
    J  = Matrix(jac(nlp, x))
    m  = eq_mask(nlp)
    cv = cons(nlp, x)
    tau = zeros(nlp.meta.ncon)
    for i in 1:nlp.meta.ncon
        v = cv[i] - nlp.meta.ucon[i]
        tau[i] = m[i] ? v : max(v, 0.0)
    end
    nt2 = dot(tau, tau)
    nt2 == 0 && return NaN
    return norm(J' * tau)^2 / nt2
end
