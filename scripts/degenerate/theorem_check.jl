# Check conditions (i)-(iv) of Theorem [bounded-selected-multipliers] on the
# stable-core suite (60 instances) + the water network.
#   (i)  fixed positive-dual inequality support S over the tail, lambda0>0
#   (ii) fixed active box-face set B over the tail
#   (iii) sigma_min of the augmented certifying matrix A_k over the tail
#         (row version needs #cols >= n+1; column version needs #cols <= n+1)
#   (iv) strict certificate at x*: A_* theta = (0,...,0,1), lambda0,lambda_S,nu_B >= t > 0
# E0 = all equality rows (the free block; most generous admissible choice).
const RDIR = joinpath(@__DIR__, "..", "..")
include(joinpath(@__DIR__, "harness.jl"))
include(joinpath(@__DIR__, "stable_core_families.jl"))
using JuMP, Clarabel, Printf, LinearAlgebra

const TAILN = 20
const ACT   = 1e-7
const SUPP  = 1e-9
const SIGTOL = 1e-6

function build_A(nlp, x, S, E0, Bfaces)
    n = length(x)
    g = grad(nlp, x); J = Matrix(jac(nlp, x))
    cols = Vector{Vector{Float64}}()
    push!(cols, vcat(g, 1.0))
    for i in S;  push!(cols, vcat(J[i, :], 1.0)); end
    for j in E0; push!(cols, vcat(J[j, :], 0.0)); end
    for (j, side) in Bfaces
        q = zeros(n); q[j] = side === :lo ? -1.0 : 1.0
        push!(cols, vcat(q, 0.0))
    end
    return reduce(hcat, cols)
end

function margin_lp(A, nS, nE)   # cols: [1 obj | nS | nE | nB]
    m = size(A, 2); nB = m - 1 - nS - nE
    mo = Model(Clarabel.Optimizer); set_silent(mo)
    @variable(mo, -1e6 <= th[1:m] <= 1e6)
    @variable(mo, -1.0 <= t <= 1.0)
    rhs = vcat(zeros(size(A, 1) - 1), 1.0)
    @constraint(mo, A * th .== rhs)
    @constraint(mo, th[1] >= t)
    for i in 1:nS; @constraint(mo, th[1 + i] >= t); end
    for i in 1:nB; @constraint(mo, th[1 + nS + nE + i] >= t); end
    @objective(mo, Max, t)
    optimize!(mo)
    return termination_status(mo) in (MOI.OPTIMAL, MOI.ALMOST_OPTIMAL) ? value(t) : -Inf
end

function check_instance(t, nlp, res)
    H = res.history; L = length(H)
    tail = H[max(1, L - TAILN + 1):L]
    n = t.n
    ineq = [i for i in 1:t.ncon if t.row_kind[i] === :ineq]
    eqs  = [i for i in 1:t.ncon if t.row_kind[i] === :eq]
    supp(e) = [i for i in ineq if e.lambdaI_raw[findfirst(==(i), ineq)] > SUPP]
    faces(x) = vcat([(j, :lo) for j in 1:n if isfinite(t.lvar[j]) && x[j] - t.lvar[j] <= ACT],
                    [(j, :hi) for j in 1:n if isfinite(t.uvar[j]) && t.uvar[j] - x[j] <= ACT])
    S = supp(tail[end]); B = faces(tail[end].x_trial)
    Jstar = Matrix(jac(nlp, t.xstar))
    eqs = [j for j in eqs if norm(Jstar[j, :]) >= 1e-6]   # healthy core only
    s_stable = all(supp(e) == S for e in tail)
    b_stable = all(faces(e.x_trial) == B for e in tail)
    l0_pos   = all(e.lambda0_raw > 0 for e in tail)
    m = 1 + length(S) + length(eqs) + length(B)
    sig = Inf; sig_first = NaN
    for (idx, e) in enumerate(tail)
        (idx == 1 || idx > length(tail) - 5) || continue
        A = build_A(nlp, e.x_trial, S, eqs, B)
        sv = svdvals(A)
        idx == 1 && (sig_first = sv[end])
        idx > length(tail) - 5 && (sig = min(sig, sv[end]))
    end
    row_ok = (m >= n + 1) && sig >= SIGTOL
    col_ok = (m <= n + 1) && sig >= SIGTOL
    Astar = build_A(nlp, t.xstar, S, eqs, B)
    tmarg = margin_lp(Astar, length(S), length(eqs))
    Md = tail[end].M_k * tail[end].dnorm
    (S = length(S), B = length(B), m = m, np1 = n + 1,
     s_stable = s_stable, b_stable = b_stable, l0_pos = l0_pos,
     sig = sig, sig_first = sig_first, row_ok = row_ok, col_ok = col_ok, tmarg = tmarg,
     iv_ok = tmarg > 1e-8, Md = Md, l0bar = tail[end].lambda0_bar,
     status = string(res.status), iters = res.iterations)
end

open(joinpath(@__DIR__, "..", "..", "results", "degenerate", "theorem_check", "theorem_check.csv"), "w") do io
    println(io, "id,tier,status,iters,nS,nB,cols,np1,i_S_stable,i_l0_pos,ii_B_stable,iii_sigma,iii_sigma_tailstart,iii_row_ok,iii_col_ok,iv_margin,iv_ok,Mk_dnorm,lambda0_bar")
    for t in ALL_STABLE_CORE()
        nlp = t.build(copy(t.starts[1]))
        solver = ISMFDSolver(nlp; verbose = false, max_iter = 20000,
            eps_feas = 1e-6, eps_stat = 1e-6, termination = :kkt,
            M_lower = 1e-1, β = 1e-3, θ = 500.0, adaptive_M = true,
            feas_slack = 0.0, time_limit_seconds = 90.0,
            subproblem_solver = ClarabelSolver(),
            restoration_solver = ProximalGradientSolver(max_iter = 100))
        res = try ISMFD.solve!(solver) catch e; nothing; end
        res === nothing && (println(io, "$(t.id),$(t.expected_tier),SOLVE_ERROR"); continue)
        r = try check_instance(t, nlp, res) catch e; nothing; end
        r === nothing && (println(io, "$(t.id),$(t.expected_tier),CHECK_ERROR,$(res.iterations)"); continue)
        @printf(io, "%s,%d,%s,%d,%d,%d,%d,%d,%s,%s,%s,%.3e,%.3e,%s,%s,%.3e,%s,%.3e,%.4f\n",
            t.id, t.expected_tier, r.status, r.iters, r.S, r.B, r.m, r.np1,
            r.s_stable, r.l0_pos, r.b_stable, r.sig, r.sig_first, r.row_ok, r.col_ok,
            r.tmarg, r.iv_ok, r.Md, r.l0bar)
        flush(io)
        @printf("%s done (%s, %d it)\n", t.id, r.status, r.iters)
    end
end
# --- P6_3 with reporting-only reselection (max-lambda0 over the dual face) ---
for t in ALL_STABLE_CORE()
    t.id == "P6_3" || continue
    nlp = t.build(copy(t.starts[1]))
    solver = ISMFDSolver(nlp; verbose = false, max_iter = 20000,
        eps_feas = 1e-6, eps_stat = 1e-6, termination = :kkt,
        M_lower = 1e-1, β = 1e-3, θ = 500.0, adaptive_M = true,
        feas_slack = 0.0, time_limit_seconds = 90.0,
        subproblem_solver = ClarabelSolver(),
        restoration_solver = ProximalGradientSolver(max_iter = 100),
        reselect_multipliers = true)
    res = ISMFD.solve!(solver)
    e = res.history[end]
    @printf("P6_3 RESELECTED: status=%s iters=%d lambda0_bar=%.6f\n",
            string(res.status), res.iterations, e.lambda0_bar)
end

# --- water network (equalities only; B = active bounds at x*) ---
include(joinpath(@__DIR__, "..", "waternet", "waternet.jl"))
let
    nlp = waternet_nlp()
    solver = ISMFDSolver(nlp; verbose = false, max_iter = 5000, ε = 1e-6,
        termination = :kkt, M_lower = 1e-1, adaptive_M = true, β = 1e-3,
        θ = 500.0, subproblem_solver = ClarabelSolver(),
        restoration_solver = ProxLinearSolver())
    res = ISMFD.solve!(solver)
    xstar = [0.5, 0.5, 0.0, 0.5^1.8, 0.0, 0.0]
    t = (n = 6, ncon = 6, row_kind = fill(:eq, 6),
         lvar = zeros(6), uvar = fill(Inf, 6), xstar = xstar,
         core_rows = collect(1:6))
    r = check_instance(t, nlp, res)
    @printf("WATERNET: status=%s iters=%d nS=%d nB=%d cols=%d np1=%d Sstable=%s l0pos=%s Bstable=%s sigma=%.3e sig0=%.3e row=%s col=%s ivmargin=%.3e Md=%.2e l0bar=%.4f\n",
            r.status, r.iters, r.S, r.B, r.m, r.np1, r.s_stable, r.l0_pos,
            r.b_stable, r.sig, r.sig_first, r.row_ok, r.col_ok, r.tmarg, r.Md, r.l0bar)
end
println("THEOREM-CHECK-DONE")
