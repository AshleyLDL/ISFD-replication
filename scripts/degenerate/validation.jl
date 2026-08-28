# Mathematical validation of the degenerate families. Writes a PASS/FAIL
# report with the underlying numbers; every claim the experiment relies on
# is checked here independently of both solvers.

using ADNLPModels, NLPModels, LinearAlgebra, Printf
using JuMP, Clarabel

include(joinpath(@__DIR__, "families.jl"))
include(joinpath(@__DIR__, "metrics.jl"))

# ------------------------------------------------------------ generic probes
"Equality-row Jacobian at x."
function eq_jacobian(nlp, x)
    J = Matrix(jac(nlp, x)); m = eq_mask(nlp)
    J[[i for i in 1:nlp.meta.ncon if m[i]], :]
end

"""
MFCQ LP at x: max t  s.t.  J_eq d = 0,  grad g_act . d <= -t for active
inequality rows,  d_j >= t at active lower bounds,  d_j <= -t at active
upper bounds,  -1 <= d <= 1.  MFCQ holds iff t* > 0 (with J_eq full row
rank, reported separately).
"""
function mfcq_lp(nlp, xs)
    J = Matrix(jac(nlp, xs)); m = eq_mask(nlp); cv = cons(nlp, xs)
    n = nlp.meta.nvar
    mo = Model(Clarabel.Optimizer); set_silent(mo)
    @variable(mo, -1 <= d[1:n] <= 1); @variable(mo, t <= 1)
    for i in 1:nlp.meta.ncon
        if m[i]
            @constraint(mo, dot(J[i, :], d) == 0)
        elseif cv[i] - nlp.meta.ucon[i] >= -ACT_TOL
            @constraint(mo, dot(J[i, :], d) <= -t)
        end
    end
    for j in 1:n
        isfinite(nlp.meta.lvar[j]) && xs[j] - nlp.meta.lvar[j] <= ACT_TOL &&
            @constraint(mo, d[j] >= t)
        isfinite(nlp.meta.uvar[j]) && nlp.meta.uvar[j] - xs[j] <= ACT_TOL &&
            @constraint(mo, d[j] <= -t)
    end
    @objective(mo, Max, t)
    optimize!(mo)
    return value(t)
end

"""
Recession direction of the KKT multiplier set at x: nonzero
(De free, Dg >= 0, Dz >= 0) with
    J_eq' De + J_gact' Dg - sum Dzl e_j + sum Dzu e_j = 0.
Two disjoint mechanisms are checked exactly:
  (a) an equality-only ray exists iff rank(J_eq) < #eq rows;
  (b) a ray with nonzero inequality/bound part comes from the LP
      max sum(Dg) + sum(Dzl) + sum(Dzu) with De free (no ep/en split, so
      cancelling pairs cannot fake a nonzero objective).
Returns max(rank deficiency indicator, LP objective); 0 => bounded set.
"""
function unbounded_mult_direction(nlp, xs)
    J = Matrix(jac(nlp, xs)); m = eq_mask(nlp); cv = cons(nlp, xs)
    n = nlp.meta.nvar
    eqi  = [i for i in 1:nlp.meta.ncon if m[i]]
    gact = [i for i in 1:nlp.meta.ncon if !m[i] &&
            cv[i] - nlp.meta.ucon[i] >= -ACT_TOL]
    lact = [j for j in 1:n if isfinite(nlp.meta.lvar[j]) &&
            xs[j] - nlp.meta.lvar[j] <= ACT_TOL]
    uact = [j for j in 1:n if isfinite(nlp.meta.uvar[j]) &&
            nlp.meta.uvar[j] - xs[j] <= ACT_TOL]
    # (a) equality-only ray: rank deficiency of J_eq
    if !isempty(eqi)
        Je = J[eqi, :]
        rk = sum(svdvals(Je) .> RANK_TOL * max(svdvals(Je)[1], eps()))
        rk < length(eqi) && return 1.0
    end
    isempty(gact) && isempty(lact) && isempty(uact) && return 0.0
    # (b) ray with nonzero inequality/bound part, De free
    mo = Model(Clarabel.Optimizer); set_silent(mo)
    @variable(mo, -10 <= De[1:length(eqi)] <= 10)
    @variable(mo, 0 <= Dg[1:length(gact)] <= 1)
    @variable(mo, 0 <= Dzl[1:length(lact)] <= 1)
    @variable(mo, 0 <= Dzu[1:length(uact)] <= 1)
    for k in 1:n
        ex = AffExpr(0.0)
        for i in 1:length(eqi);  add_to_expression!(ex, J[eqi[i], k],  De[i]);  end
        for i in 1:length(gact); add_to_expression!(ex, J[gact[i], k], Dg[i]);  end
        for i in 1:length(lact); lact[i] == k && add_to_expression!(ex, -1.0, Dzl[i]); end
        for i in 1:length(uact); uact[i] == k && add_to_expression!(ex,  1.0, Dzu[i]); end
        @constraint(mo, ex == 0)
    end
    obj = AffExpr(0.0)
    foreach(v -> add_to_expression!(obj, 1.0, v), Dg)
    foreach(v -> add_to_expression!(obj, 1.0, v), Dzl)
    foreach(v -> add_to_expression!(obj, 1.0, v), Dzu)
    @objective(mo, Max, obj)
    optimize!(mo)
    return objective_value(mo)
end

"Projected-gradient stationarity residual at (x*, analytic y*)."
station_at(nlp, xs, ys) = stationarity_residual(nlp, xs, ys)[1]

# ------------------------------------------------------------ the report
function run_validation(outpath)
    lines = String[]; npass = Ref(0); nfail = Ref(0)
    function check(name, ok, detail)
        (ok ? npass : nfail)[] += 1
        push!(lines, "| $(ok ? "PASS" : "FAIL") | $name | $detail |")
    end

    fams = Dict(
        :pr1 => product_redundant(1, 1.0),
        :pr2 => product_redundant(2, 1.0),
        :pr3 => product_redundant(3, 1.0),
        :opp => opposing_inequalities(4),
        :tan => tangent_circles(1.0, 1.0),
        :wat => water_network(1.0, 1.852),
        :red => redundant_equalities(3, :ones),
    )
    # analytic KKT multipliers at x* (convention L = f + y'c)
    p = 1.852; k = p * 1.0^(p - 1)
    ystar = Dict(
        :pr1 => [-1.0, 0.0],
        :pr2 => [0.0, 0.0],
        :pr3 => [0.0, 0.0],
        :opp => vcat(max.(-[(-1.0)^(i+1)/4 for i in 1:4], 0.0),
                     max.([(-1.0)^(i+1)/4 for i in 1:4], 0.0)),
        :tan => [0.0, 0.0],
        :wat => [-k / 2, 0.0, 0.0, 0.5, 0.5, 0.0],
        :red => fill(-1.0 / 3, 3),
    )

    # -- 1. exact solution residuals ------------------------------------
    for (key, fam) in fams
        nlp = fam.build(copy(fam.starts[1]))
        fe = feas_norm(nlp, fam.xstar)
        st = station_at(nlp, fam.xstar, ystar[key])
        check("exact solution: $(fam.name)($(fam.params))",
              fe <= 1e-9 && st <= 1e-8,
              @sprintf("feas=%.2e, stationarity with analytic y*=%.2e", fe, st))
    end

    # -- 2. MFCQ failure at each known solution -------------------------
    for (key, fam) in fams
        nlp = fam.build(copy(fam.starts[1]))
        Je = eq_jacobian(nlp, fam.xstar)
        rk = size(Je, 1) == 0 ? 0 :
             sum(svdvals(Je) .> RANK_TOL * max(svdvals(Je)[1], eps()))
        t = mfcq_lp(nlp, fam.xstar)
        rankfail = size(Je, 1) > 0 && rk < size(Je, 1)
        check("MFCQ fails: $(fam.name)($(fam.params))",
              rankfail || t <= 1e-7,
              @sprintf("rank(J_eq)=%d of %d rows; MFCQ-LP t*=%.2e", rk, size(Je, 1), t))
    end

    # -- 3. unbounded multiplier directions ------------------------------
    for (key, fam) in fams
        nlp = fam.build(copy(fam.starts[1]))
        v = unbounded_mult_direction(nlp, fam.xstar)
        check("unbounded multiplier direction: $(fam.name)($(fam.params))",
              v > 1e-6,
              @sprintf("recession-LP objective=%.3e (0 would mean bounded)", v))
    end

    # -- 4. product_redundant(q=1) PL ratio -------------------------------
    let fam = fams[:pr1], nlp = fam.build([0.5, 0.5])
        rhos = [pl_ratio(nlp, [u, 0.0]) for u in (1e-1, 1e-2, 1e-3, 1e-4)]
        rho_s = pl_ratio(nlp, [1e-2, 0.5])
        check("PL ratio, q=1 (s=0 slice)",
              all(abs.(rhos .- 1.0) .< 1e-6) && rho_s >= 1.0,
              @sprintf("rho(u,0)=%s; rho(1e-2,0.5)=%.4f >= 1", string(round.(rhos, digits=8)), rho_s))
    end

    # -- 5. product_redundant(q>1) PL decay -------------------------------
    for (key, q) in ((:pr2, 2), (:pr3, 3))
        nlp = fams[key].build([0.5, 0.5])
        us = [10.0^(-e) for e in 1:4]
        rhos = [pl_ratio(nlp, [u, 0.0]) for u in us]
        slope = (log(rhos[end]) - log(rhos[1])) / (log(us[end]) - log(us[1]))
        check("PL decay, q=$q (slope 2q-2 = $(2q-2))",
              abs(slope - (2q - 2)) < 1e-3 && rhos[end] < 1e-4,
              @sprintf("log-log slope=%.4f, rho(1e-4)=%.2e", slope, rhos[end]))
    end

    # -- 6. tangent-circle PL decay ---------------------------------------
    let fam = fams[:tan], nlp = fam.build([0.5, 0.5])
        ts = [10.0^(-e) for e in 1:4]
        rhos = [pl_ratio(nlp, [1.0, t]) for t in ts]
        slope = (log(rhos[end]) - log(rhos[1])) / (log(ts[end]) - log(ts[1]))
        ratio8 = rhos[end] / ts[end]^2
        check("PL decay, tangent circles (rho ~ 8 x2^2)",
              abs(slope - 2) < 1e-2 && abs(ratio8 - 8) < 0.1,
              @sprintf("slope=%.4f, rho/x2^2 at 1e-4 = %.4f", slope, ratio8))
    end

    # -- 7. water-network exact solution ----------------------------------
    let fam = fams[:wat], nlp = fam.build(copy(fam.starts[1]))
        fe = feas_norm(nlp, fam.xstar)
        ob = obj(nlp, fam.xstar)
        check("water network exact solution",
              fe <= 1e-9 && abs(ob - 1.0^1.852) <= 1e-12,
              @sprintf("feas=%.2e, obj=%.12f (= a^p)", fe, ob))
    end

    open(outpath, "w") do io
        println(io, "# Degenerate-families validation report\n")
        println(io, "Conventions: inequality rows c(x) <= 0; L = f + y'c;")
        println(io, "ACT_TOL = $(ACT_TOL), RANK_TOL = $(RANK_TOL).\n")
        println(io, "| result | test | detail |")
        println(io, "|---|---|---|")
        foreach(l -> println(io, l), lines)
        println(io, "\n**$(npass[]) passed, $(nfail[]) failed.**")
    end
    return npass[], nfail[]
end
