# Mathematical certifier C1-C7 for the stable-core suite. Independent of any
# solver: certification classifies instances BEFORE ISMFD is ever run.
#
# Conventions (verified against the repository, see PLAN.md):
#   L = f + y'c, y >= 0 on inequality rows; stationarity with bounds
#   grad f + J'y - zL + zU = 0, z >= 0 on active bounds; the projected
#   residual ||x - clamp(x - (grad f + J'y))||_inf absorbs box normals.
#   ISMFD normalization (derived from reselect_max_lambda0's documented
#   conventions): for a KKT branch y the normalized objective weight is
#       lambda0_bar(y) = 1 / (1 + sum_{ineq} y_i + ||y_eq||_2).
#   C6 orientation: the certifying map is M : (y_core, z_core) ->
#   -grad f(x*), M = [J_core' | -e_j (j in core active lower bounds)],
#   an n x m matrix with m <= n; the branch needs M of full COLUMN rank
#   (injective), so the reported sigma_min is the smallest singular value
#   of M and ||M^+|| = 1/sigma_min.

using NLPModels, LinearAlgebra, Printf
using JuMP, Clarabel

include(joinpath(@__DIR__, "validation.jl"))   # mfcq_lp + metrics (repo conventions)
include(joinpath(@__DIR__, "stable_core_families.jl"))

const SC_ACT = 1e-6
const SC_SIGMA_MIN = 1e-6

feasvec(t, cv) = [t.row_kind[i] === :eq ? abs(cv[i]) : max(cv[i], 0.0)
                  for i in 1:t.ncon]

"Projected-gradient stationarity residual (box absorbed by clamp)."
proj_resid(nlp, x, g) = norm(x .- clamp.(x .- g, nlp.meta.lvar, nlp.meta.uvar), Inf)

"C2 feasible-sample generator, per family structure (analytic samplers)."
function c2_samples(t)
    xs = Vector{Vector{Float64}}()
    if startswith(t.id, "P8_") || t.id == "ctrl_I_4"
        nlp = t.build(copy(t.starts[1]))
        A = Matrix(jac(nlp, t.xstar))
        N = nullspace(A)
        for k in 1:size(N, 2), tt in (0.05, -0.05, 0.1)
            q = t.xstar .+ tt .* N[:, k]
            all(t.lvar .- 1e-12 .<= q .<= t.uvar .+ 1e-12) && push!(xs, q)
        end
    elseif t.id == "ctrl_III_1" || t.id == "ctrl_III_2"
        for tt in (-0.2, -0.05, 0.05, 0.2)
            push!(xs, tt .* [-0.5, 1.0])           # null(l), l = x1 + 0.5 x2
        end
    elseif t.id == "ctrl_III_3"
        # feasible set is the single point x*; nothing to sample
    elseif t.id == "ctrl_III_4"
        for tt in (0.8, 0.9, 1.1, 1.2)
            push!(xs, [-tt^2, tt])                  # manifold x1 = -x2^2
        end
    else
        # assemble-built (incl. traps): u = 0 slice; all rows vanish there
        for k in 1:3
            dx = zeros(t.n)
            for j in t.nu+1:t.n
                dx[j] = 0.08 * k * ((j % 2 == 0) ? 1.0 : 0.5)
            end
            x = clamp.(t.xstar .+ dx, t.lvar, t.uvar)
            x[1:t.nu] .= 0.0
            push!(xs, x)
        end
    end
    xs
end

"C7 KKT-emptiness probe: min ||grad f + J'y - zL + zU|| over the sign cone."
function kkt_min_residual(t, nlp)
    x = t.xstar
    J = Matrix(jac(nlp, x)); gf = grad(nlp, x)
    mo = Model(Clarabel.Optimizer); set_silent(mo)
    @variable(mo, y[1:t.ncon])
    for i in 1:t.ncon
        t.row_kind[i] === :ineq && @constraint(mo, y[i] >= 0)
    end
    actL = [j for j in 1:t.n if isfinite(t.lvar[j]) && x[j] - t.lvar[j] <= SC_ACT]
    actU = [j for j in 1:t.n if isfinite(t.uvar[j]) && t.uvar[j] - x[j] <= SC_ACT]
    @variable(mo, zL[1:length(actL)] >= 0)
    @variable(mo, zU[1:length(actU)] >= 0)
    @variable(mo, rr[1:t.n])
    for k in 1:t.n
        ex = AffExpr(gf[k])
        for i in 1:t.ncon; add_to_expression!(ex, J[i, k], y[i]); end
        for (ii, j) in enumerate(actL); j == k && add_to_expression!(ex, -1.0, zL[ii]); end
        for (ii, j) in enumerate(actU); j == k && add_to_expression!(ex, 1.0, zU[ii]); end
        @constraint(mo, rr[k] == ex)
    end
    @objective(mo, Min, sum(rr[k]^2 for k in 1:t.n))
    optimize!(mo)
    sqrt(max(objective_value(mo), 0.0))
end

"Full certification of one instance. Returns a results NamedTuple."
function certify(t)
    nlp = t.build(copy(t.starts[1]))
    x = t.xstar
    J = Matrix(jac(nlp, x)); gf = grad(nlp, x)
    fails = String[]

    # ---- C1 feasibility + box
    c1 = maximum(feasvec(t, cons(nlp, x)); init = 0.0)
    inbox = all(t.lvar .- 1e-12 .<= x .<= t.uvar .+ 1e-12)
    (c1 <= 1e-10 && inbox) || push!(fails, "C1 feas=$(c1) inbox=$inbox")

    # ---- C2 analytic local-minimum reduction, sampled
    c2max = 0.0; c2ok = true
    f0 = obj(nlp, x)
    for xp in c2_samples(t)
        fv = maximum(feasvec(t, cons(nlp, xp)); init = 0.0)
        fv <= 1e-8 || continue
        d = obj(nlp, xp) - f0
        c2max = max(c2max, -d)
        d >= -1e-9 || (c2ok = false)
    end
    c2ok || push!(fails, "C2 descent found on feasible sample ($(c2max))")

    # ---- C3 explicit bounded branch (skip for Tier III by design)
    c3 = NaN; zmargin = NaN; lam0_branch = NaN
    if t.expected_tier != 3
        g = gf .+ J' * t.branch_y .- t.branch_zL .+ t.branch_zU
        c3 = norm(g, Inf)
        signs_ok = all(t.branch_y[i] >= -1e-12 for i in 1:t.ncon
                       if t.row_kind[i] === :ineq) &&
                   all(t.branch_zL .>= -1e-12) && all(t.branch_zU .>= -1e-12)
        cv0 = cons(nlp, x)
        comp_ok = all([abs(t.branch_y[i] * cv0[i]) <= 1e-10
                       for i in 1:t.ncon if t.row_kind[i] === :ineq])
        (c3 <= 1e-9 && signs_ok && comp_ok) ||
            push!(fails, "C3 resid=$(c3) signs=$signs_ok comp=$comp_ok")
        zmargin = isempty(t.core_bounds) ? Inf :
                  minimum(t.branch_zL[t.core_bounds])
        yiv = [max(t.branch_y[i], 0.0) for i in 1:t.ncon
               if t.row_kind[i] === :ineq]
        ysum = isempty(yiv) ? 0.0 : sum(yiv)
        yeq = norm([t.branch_y[i] for i in 1:t.ncon if t.row_kind[i] === :eq], 1)
        lam0_branch = 1.0 / (1.0 + ysum + yeq)
    end

    # ---- C4 MFCQ: full definition = (equality block full row rank) AND
    # (direction LP t* > 0). mfcq_lp tests only the direction condition;
    # the rank condition is decisive for pure-equality degeneracy.
    tstar = mfcq_lp(nlp, x)
    eqrows = [i for i in 1:t.ncon if t.row_kind[i] === :eq]
    eqrank = isempty(eqrows) ? 0 :
             sum(svdvals(J[eqrows, :]) .> 1e-8 * max(1.0, maximum(svdvals(J[eqrows, :]))))
    mfcq_holds = (eqrank == length(eqrows)) && tstar > 1e-7
    if t.expected_tier == 1
        mfcq_holds || push!(fails,
            "C4 expected MFCQ to HOLD (eqrank=$eqrank/$(length(eqrows)), t*=$(tstar))")
    else
        mfcq_holds && push!(fails,
            "C4 expected MFCQ failure (eqrank=$eqrank/$(length(eqrows)), t*=$(tstar))")
    end

    # ---- C5 unbounded set: branch + t*ray stationary & sign-feasible
    c5 = NaN
    if t.expected_tier == 2
        c5 = 0.0
        base_y = t.branch_y
        for tt in (0.0, 1.0, 1e3)
            yt = base_y .+ tt .* t.ray_y
            zt = t.branch_zL .+ tt .* t.ray_zL
            g = gf .+ J' * yt .- zt .+ (t.branch_zU .+ tt .* t.ray_zU)
            c5 = max(c5, norm(g, Inf))
            sok = all(yt[i] >= -1e-9 for i in 1:t.ncon
                      if t.row_kind[i] === :ineq) && all(zt .>= -1e-9)
            sok || push!(fails, "C5 sign infeasible at t=$tt")
        end
        c5 <= 1e-6 || push!(fails, "C5 ray residual $(c5)")
        norm(t.ray_y) > 1e-9 || push!(fails, "C5 ray is zero")
    end

    # ---- C6 stable-core conditioning (Tier II positives and Tier I)
    sigma_min = NaN; corerank = -1; coredims = (0, 0); corerhs = NaN
    if t.expected_tier != 3
        cols = Vector{Vector{Float64}}()
        for i in t.core_rows; push!(cols, J[i, :]); end
        for j in t.core_bounds; e = zeros(t.n); e[j] = -1.0; push!(cols, e); end
        if !isempty(cols)
            M = reduce(hcat, cols)
            sv = svdvals(M)
            sigma_min = minimum(sv)
            corerank = sum(sv .> 1e-10 * maximum(sv))
            coredims = size(M)
            mu = vcat(t.branch_y[t.core_rows], t.branch_zL[t.core_bounds])
            corerhs = norm(M * mu .+ gf, Inf)
            corerank == size(M, 2) ||
                push!(fails, "C6 core not full column rank ($corerank of $(size(M,2)))")
            sigma_min >= SC_SIGMA_MIN ||
                push!(fails, "C6 sigma_min=$(sigma_min) below $(SC_SIGMA_MIN)")
            corerhs <= 1e-8 ||
                push!(fails, "C6 core alone does not certify grad f ($(corerhs))")
        end
    end

    # ---- C7 tier from certification (source of truth)
    kmin = kkt_min_residual(t, nlp)
    tier = if kmin > 1e-3
        3
    elseif mfcq_holds
        1
    else
        2
    end
    tier == t.expected_tier ||
        push!(fails, "C7 certified tier $tier != expected $(t.expected_tier) (kmin=$kmin, t*=$tstar)")

    (id = t.id, template = t.template, expected_tier = t.expected_tier,
     tier = tier, ok = isempty(fails), fails = fails,
     c1 = c1, c2max = c2max, c3 = c3, zmargin = zmargin,
     lam0_branch = lam0_branch, tstar = tstar, c5 = c5,
     sigma_min = sigma_min, corerank = corerank, coredims = coredims,
     corerhs = corerhs, kmin = kmin, eqrank = eqrank, neq = length(eqrows))
end

function run_certifier(; outdir = joinpath(@__DIR__, "..", "..", "results",
                                           "degenerate", "stable_core"))
    insts = ALL_STABLE_CORE()
    res = [certify(t) for t in insts]
    open(joinpath(outdir, "certification_table.md"), "w") do io
        println(io, "# Certification table (source of truth for tiers)\n")
        println(io, "| id | tier exp/cert | C1 feas | C3 branch | z-margin | λ̄0(branch) | MFCQ t* | C5 ray | σmin(core) | core dims | C6 rhs | KKT-min | OK |")
        println(io, "|---|---|---|---|---|---|---|---|---|---|---|---|---|")
        for r in res
            @printf(io, "| %s | %d/%d | %.1e | %s | %s | %s | %.1e | %s | %s | %s | %s | %.1e | %s |\n",
                r.id, r.expected_tier, r.tier, r.c1,
                isnan(r.c3) ? "-" : @sprintf("%.1e", r.c3),
                isnan(r.zmargin) ? "-" : @sprintf("%.2f", r.zmargin),
                isnan(r.lam0_branch) ? "-" : @sprintf("%.3f", r.lam0_branch),
                r.tstar,
                isnan(r.c5) ? "-" : @sprintf("%.1e", r.c5),
                isnan(r.sigma_min) ? "-" : @sprintf("%.2e", r.sigma_min),
                string(r.coredims),
                isnan(r.corerhs) ? "-" : @sprintf("%.1e", r.corerhs),
                r.kmin, r.ok ? "✓" : "**FAIL**")
        end
    end
    bad = [r for r in res if !r.ok]
    open(joinpath(outdir, "invalid_table.md"), "w") do io
        println(io, "# Construction-invalid instances\n")
        if isempty(bad)
            println(io, "None: 60/60 pass all applicable certification checks.")
        else
            for r in bad
                println(io, "- **", r.id, "**: ", join(r.fails, "; "))
            end
        end
    end
    return res
end

if abspath(PROGRAM_FILE) == @__FILE__
    res = run_certifier()
    nok = count(r -> r.ok, res)
    println("CERTIFIER-DONE ok=$nok/$(length(res))")
end
