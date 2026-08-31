# Breadth test over 20 further instances (extra20_families.jl).
#
#   julia --project=scripts scripts/degenerate/breadth_test.jl
#
# Preregistered predictions (fixed before running):
#   set_unb : recession direction exists at x*
#   ismfd   : ISMFD's certificate at ITS OWN final iterate is bounded
#             (||lambda/lambda0|| <= 1e2); "slow" flags possible >cap runs
#   ipopt   : IPOPT default returns max(cons,bound) mult <= 1e2

using Printf

include(joinpath(@__DIR__, "families.jl"))
include(joinpath(@__DIR__, "harness.jl"))
include(joinpath(@__DIR__, "validation.jl"))
include(joinpath(@__DIR__, "extra20_families.jl"))

const BT_OUT = joinpath(@__DIR__, "..", "..", "results", "degenerate", "breadth")
const BT_TRAJ = joinpath(BT_OUT, "traj")
mkpath(BT_TRAJ)

# (set_unb, ismfd_bounded, ipopt_bounded)  -- preregistered
PRED = Dict(
    "b_opp_d10"        => (true,  true,  false),
    "b_opp_d20"        => (true,  true,  false),
    "b_rotopp_r5"      => (true,  true,  false),
    "b_red_m6geo"      => (true,  true,  false),  # m>n: Ipopt rejects
    "b_rednl_m3"       => (true,  true,  false),  # m>n: Ipopt rejects
    "b_ctrl_samedir"   => (false, true,  true),
    "b_eq_disguise"    => (true,  true,  true),   # constant eq degeneracy, m=n
    "b_tan_diffr"      => (true,  true,  false),
    "b_ellipse_circle" => (true,  true,  false),
    "b_parab_line"     => (true,  true,  false),
    "b_internal_tan"   => (true,  true,  false),
    "b_quartic"        => (true,  true,  false),
    "b_cubic_empty"    => (true,  false, false),  # KKT empty: FJ only, lambda0 -> 0
    "b_sqmanifold"     => (true,  false, false),  # KKT empty
    "b_axes_cross"     => (false, true,  true),   # regular at solution
    "b_curved_e5"      => (true,  true,  true),   # E5 pattern: slow ISMFD
    "b_e5_doubled"     => (true,  true,  true),   # E5 pattern: slow ISMFD
    "b_water_a2"       => (true,  true,  false),
    "b_water_p15"      => (true,  true,  false),
    "b_hybrid_r4"      => (true,  true,  false),
)
SLOW = Set(["b_curved_e5", "b_e5_doubled", "b_quartic"])

signs = (ismfd = 1.0, ipopt = 1.0)

# ISMFD with a breadth budget (E5 taught us the transient scale)
function run_ismfd_long(nlp, tol, sgn)
    solver = ISMFDSolver(nlp;
        verbose = false, max_iter = 100000, eps_feas = tol, eps_stat = tol,
        termination = :kkt, M_lower = 1e-1, β = 1e-3, θ = 500.0, adaptive_M = true, feas_slack = 0.0, time_limit_seconds = 420.0,
        subproblem_solver = ClarabelSolver(),
        reduction_solver = ProximalGradientSolver(max_iter = 100),
        second_order = false, curvature_normalize = :fritzjohn)
    t = @elapsed res = ISMFD.solve!(solver)
    rows = NamedTuple[]
    for e in res.history[max(1, end-0):end]   # final row only (traj kept lean)
        y_fj = ISMFD.nlp_constraint_multipliers(nlp, e.lambdaI_raw, e.lambdaE_raw)
        y_kkt = e.lambda0_raw > 0 ? sgn .* y_fj ./ e.lambda0_raw :
                fill(Inf, length(y_fj))
        kn = e.lambda0_raw > 0 ? norm(y_kkt, Inf) : Inf
        cm = norm(vcat(e.lambdaI_bar, e.lambdaE_bar), Inf)
        push!(rows, merge((iter = e.iter,),
              traj_row(nlp, e.x_trial, y_kkt;
                       lambda0_bar = e.lambda0_bar, cons_mult = cm, kkt_norm = kn)))
    end
    lam0s = [e.lambda0_bar for e in res.history]
    (rows = rows, status = string(res.status), iters = res.iterations, time = t,
     lambda0_terminal = isempty(lam0s) ? NaN : lam0s[end],
     lambda0_min = isempty(lam0s) ? NaN : minimum(lam0s))
end

lines = String[]
nhit = Ref(0); nmiss = Ref(0)
open(joinpath(BT_OUT, "runs.csv"), "w") do io
    write(io, RUNS_HDR)
    for fam in BREADTH20()
        nlp = fam.build(copy(fam.starts[1]))
        fe  = feas_norm(nlp, fam.xstar)
        rec = unbounded_mult_direction(nlp, fam.xstar)
        set_unb = rec > 1e-6
        lm = get(fam, :lm, false)
        outs = Dict{String,Any}()
        for (label, go) in [
            ("ISMFD",      () -> run_ismfd_long(fam.build(copy(fam.starts[1])), 1e-6, signs.ismfd)),
            ("IPOPT",      () -> run_ipopt(fam.build(copy(fam.starts[1])), 1e-6, signs.ipopt; brf0=false, lm)),
            ("IPOPT_brf0", () -> run_ipopt(fam.build(copy(fam.starts[1])), 1e-6, signs.ipopt; brf0=true,  lm))]
            out = go()
            outs[label] = out
            rid = join([fam.name, label], "_")
            println(io, runs_csv_row(rid, fam, 1, label, 1e-6, out)); flush(io)
            write_traj(joinpath(BT_TRAJ, rid * ".csv"), out.rows)
        end
        ism = outs["ISMFD"]; ipo = outs["IPOPT"]
        ism_y = ism.rows[end].kkt_rescaled_norm
        ipo_y = max(ipo.rows[end].cons_mult_norm, ipo.rows[end].bound_mult_norm)
        p = PRED[fam.name]
        hits = (set_unb == p[1], (ism_y <= 1e2) == p[2], (ipo_y <= 1e2) == p[3])
        foreach(h -> (h ? nhit : nmiss)[] += 1, hits)
        mark(h) = h ? "✓" : "✗"
        push!(lines, @sprintf("| %s | feas(x*)=%.0e | rec=%.0e %s | ‖y‖=%.2e λ̄0=%.3f %s %s%s | %.2e %s |",
              fam.name, fe, rec, mark(hits[1]),
              ism_y, ism.lambda0_terminal, ism.status, mark(hits[2]),
              fam.name in SLOW ? " (slow-flag)" : "",
              ipo_y, mark(hits[3])))
        @printf("%-18s rec=%.1e  ISMFD ‖y‖=%.2e λ̄0=%.3f it=%d %s %s | IPOPT ‖y‖=%.2e %s\n",
                fam.name, rec, ism_y, ism.lambda0_terminal, ism.iters,
                ism.status, mark(hits[2]), ipo_y, mark(hits[3]))
    end
end
open(joinpath(BT_OUT, "report.md"), "w") do io
    println(io, "# Breadth test: 20 instances, preregistered\n")
    println(io, "| instance | x* check | set (pred✓/✗) | ISMFD | IPOPT |")
    println(io, "|---|---|---|---|---|")
    foreach(l -> println(io, l), lines)
    println(io, "\n**Prediction cells: $(nhit[]) hit, $(nmiss[]) miss (of $(nhit[]+nmiss[])).**")
end
println("BREADTH-DONE hits=$(nhit[]) misses=$(nmiss[])")
