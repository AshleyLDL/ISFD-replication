# Offline subproblem-dual diagnostics (never fed back into ISMFD).
#
# At a stored iterate x with reported FJ residual r_rep, the FJ certificate
# band is linearized exactly as the box projection acts componentwise:
#     g(lam) = lam0*grad f(x) + J(x)' * lam,
#     interior coord:      -delta <= g_k <= delta,
#     active lower bound:   g_k >= -delta,
#     active upper bound:   g_k <=  delta,
# over the subproblem-dual normalization used by ISMFD (verified from
# reselect_max_lambda0): lam0 >= 0, lamI >= 0, lam0 + sum(lamI) = 1,
# lamE free; lambda0_bar = lam0 / (1 + ||lamE||_1)  [paper eq. (6)].
#
# D1: maximize lam0 over the band (tiny l1 tie-break on lamE), report
#     lam0_max and lambda0_bar at the maximizer.
# D2: minimum certificate "norm" in the exact de-normalization functional
#     m(y) = sum(y_ineq) + ||y_eq||_1   (so that m matches 1/lambda0_bar - 1)
#     over the KKT-unit band with delta_y = delta / max(lam0_max, 1e-12).
# Q = m_reported / max(m_min, 1e-14).

using NLPModels, LinearAlgebra, JuMP, Clarabel, Printf

const DD_ACT = 1e-6

function _bands(nlp, x, g_expr_len)
    lo = nlp.meta.lvar; up = nlp.meta.uvar
    kindv = fill(:int, length(x))
    for j in eachindex(x)
        isfinite(lo[j]) && x[j] - lo[j] <= DD_ACT && (kindv[j] = :lb)
        isfinite(up[j]) && up[j] - x[j] <= DD_ACT && (kindv[j] = :ub)
    end
    kindv
end

"D1: max lam0 over the FJ band. Returns (lam0_max, lam0bar_max) or nothing."
function diag_max_lambda0(nlp, x, row_kind, delta)
    J = Matrix(jac(nlp, x)); gf = grad(nlp, x); n = length(x)
    ncon = length(row_kind)
    kindv = _bands(nlp, x, n)
    mo = Model(Clarabel.Optimizer); set_silent(mo)
    @variable(mo, lam0 >= 0)
    @variable(mo, lam[1:ncon])
    ineq = [i for i in 1:ncon if row_kind[i] === :ineq]
    eqi  = [i for i in 1:ncon if row_kind[i] === :eq]
    for i in ineq; @constraint(mo, lam[i] >= 0); end
    simp = AffExpr(0.0); add_to_expression!(simp, 1.0, lam0)
    for i in ineq; add_to_expression!(simp, 1.0, lam[i]); end
    @constraint(mo, simp == 1)
    @variable(mo, tE >= 0)
    if isempty(eqi)
        @constraint(mo, tE == 0)
    else
        @constraint(mo, [tE; [lam[i] for i in eqi]] in MOI.NormOneCone(1 + length(eqi)))
    end
    for k in 1:n
        ex = AffExpr(0.0); add_to_expression!(ex, gf[k], lam0)
        for i in 1:ncon; add_to_expression!(ex, J[i, k], lam[i]); end
        if kindv[k] === :lb
            @constraint(mo, ex >= -delta)
        elseif kindv[k] === :ub
            @constraint(mo, ex <= delta)
        else
            @constraint(mo, ex <= delta); @constraint(mo, ex >= -delta)
        end
    end
    @objective(mo, Max, lam0 - 1e-6 * tE)
    optimize!(mo)
    termination_status(mo) in (MOI.OPTIMAL, MOI.ALMOST_OPTIMAL) || return nothing
    l0 = value(lam0); te = value(tE)
    (lam0_max = l0, lam0bar_max = l0 / (1 + te))
end

"D2: min certificate functional m(y)=sum(y_ineq)+||y_eq|| over the KKT band."
function diag_min_certificate(nlp, x, row_kind, delta_y)
    J = Matrix(jac(nlp, x)); gf = grad(nlp, x); n = length(x)
    ncon = length(row_kind)
    kindv = _bands(nlp, x, n)
    mo = Model(Clarabel.Optimizer); set_silent(mo)
    @variable(mo, y[1:ncon])
    ineq = [i for i in 1:ncon if row_kind[i] === :ineq]
    eqi  = [i for i in 1:ncon if row_kind[i] === :eq]
    for i in ineq; @constraint(mo, y[i] >= 0); end
    @variable(mo, tE >= 0)
    if isempty(eqi)
        @constraint(mo, tE == 0)
    else
        @constraint(mo, [tE; [y[i] for i in eqi]] in MOI.NormOneCone(1 + length(eqi)))
    end
    for k in 1:n
        ex = AffExpr(gf[k])
        for i in 1:ncon; add_to_expression!(ex, J[i, k], y[i]); end
        if kindv[k] === :lb
            @constraint(mo, ex >= -delta_y)
        elseif kindv[k] === :ub
            @constraint(mo, ex <= delta_y)
        else
            @constraint(mo, ex <= delta_y); @constraint(mo, ex >= -delta_y)
        end
    end
    ob = AffExpr(0.0); add_to_expression!(ob, 1.0, tE)
    for i in ineq; add_to_expression!(ob, 1.0, y[i]); end
    @objective(mo, Min, ob)
    optimize!(mo)
    termination_status(mo) in (MOI.OPTIMAL, MOI.ALMOST_OPTIMAL) || return nothing
    (m_min = objective_value(mo),)
end

"""
Run both diagnostics at a history entry `e` (needs e.x_trial, e.r_trial,
e.lambda0_bar). Returns a NamedTuple row for the diagnostics table.
"""
function dual_diagnostics_at(nlp, row_kind, e)
    x = e.x_trial
    delta = isfinite(e.r_trial) ? max(2.0 * e.r_trial, 1e-9) : 1e3
    d1 = try
        diag_max_lambda0(nlp, x, row_kind, delta)
    catch
        nothing
    end
    lam0_max = d1 === nothing ? NaN : d1.lam0_max
    lam0bar_max = d1 === nothing ? NaN : d1.lam0bar_max
    d2 = nothing
    if d1 !== nothing && isfinite(lam0_max)
        delta_y = delta / max(lam0_max, 1e-12)
        d2 = try
            diag_min_certificate(nlp, x, row_kind, delta_y)
        catch
            nothing
        end
    end
    m_min = d2 === nothing ? Inf : d2.m_min
    m_rep = e.lambda0_bar > 0 ? 1.0 / e.lambda0_bar - 1.0 : Inf
    Q = m_rep / max(m_min, 1e-14)
    verdict = if d1 === nothing
        "diag-LP-failed(prox-nonlinear regime)"
    elseif d2 === nothing || !isfinite(m_min)
        "no-bounded-branch(delta)"
    elseif isfinite(m_rep) && Q <= 10.0
        "tracks-min-branch"
    else
        "other-branch"
    end
    (iter = e.iter, r_fj = e.r_trial, lam0bar_rep = e.lambda0_bar,
     m_rep = m_rep, lam0_max = lam0_max, lam0bar_max = lam0bar_max,
     m_min = m_min, Q = Q, verdict = verdict)
end
