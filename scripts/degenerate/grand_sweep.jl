# Grand sweep: multistart robustness (A) + tolerance drift (B).
#
#   julia --project=scripts scripts/degenerate/grand_sweep.jl <chunk 1..3>
#
# A: all 36 instances x 5 seeded random starts x {ISMFD, IPOPT}, tol 1e-6.
# B: 12 representative instances x tol {1e-4,1e-6,1e-8} x both solvers,
#    canonical start. IPOPT is final-point only here (no capped re-solves).

using Printf, Random

include(joinpath(@__DIR__, "families.jl"))
include(joinpath(@__DIR__, "harness.jl"))
include(joinpath(@__DIR__, "extra_families.jl"))
include(joinpath(@__DIR__, "extra20_families.jl"))

const SW_OUT = joinpath(@__DIR__, "..", "..", "results", "degenerate", "sweep")
mkpath(SW_OUT)

wraplm(t, lm) = merge(t, (lm = lm,))
REGISTRY = vcat(
    Any[wraplm(product_redundant(1, 1.0), false),
        wraplm(product_redundant(2, 1.0), false),
        wraplm(product_redundant(3, 1.0), false),
        wraplm(opposing_inequalities(4), false),
        wraplm(tangent_circles(1.0, 1.0), false),
        wraplm(water_network(1.0, 1.852), true),
        wraplm(water_network(1.0, 2.0), false),
        wraplm(redundant_equalities(3, :ones), false)],
    Any[wraplm(f, false) for f in EXTRA_FAMILIES()],
    Any[f for f in BREADTH20()])
@assert length(REGISTRY) == 36

TOLSWEEP = Set(["product_redundant", "opposing_inequalities", "tangent_circles",
                "water_network", "redundant_equalities", "e5_eq_redundant_ineq",
                "e6_kkt_empty", "b_opp_d10", "b_eq_disguise", "b_internal_tan",
                "b_quartic", "b_ctrl_samedir"])

function run_ismfd_sweep(nlp, tol, sgn)
    solver = ISMFDSolver(nlp;
        verbose = false, max_iter = 100000, eps_feas = tol, eps_stat = tol,
        termination = :kkt, M_lower = 1e-1, β = 1e-3, θ = 500.0, adaptive_M = true, feas_slack = 0.0, time_limit_seconds = 420.0,
        subproblem_solver = ClarabelSolver(),
        restoration_solver = ProximalGradientSolver(max_iter = 100),
        second_order = false, curvature_normalize = :fritzjohn)
    t = @elapsed res = ISMFD.solve!(solver)
    e = res.history[end]
    y_fj = ISMFD.nlp_constraint_multipliers(nlp, e.lambdaI_raw, e.lambdaE_raw)
    y_kkt = e.lambda0_raw > 0 ? sgn .* y_fj ./ e.lambda0_raw : fill(Inf, length(y_fj))
    kn = e.lambda0_raw > 0 ? norm(y_kkt, Inf) : Inf
    cm = norm(vcat(e.lambdaI_bar, e.lambdaE_bar), Inf)
    row = merge((iter = e.iter,), traj_row(nlp, e.x_trial, y_kkt;
                lambda0_bar = e.lambda0_bar, cons_mult = cm, kkt_norm = kn))
    lam0s = [h.lambda0_bar for h in res.history]
    (rows = [row], status = string(res.status), iters = res.iterations, time = t,
     lambda0_terminal = lam0s[end], lambda0_min = minimum(lam0s))
end

function run_ipopt_final(nlp, tol, sgn; lm::Bool)
    local st
    t = @elapsed st = try
        ipopt(nlp; ipopt_opts(tol; brf0 = false, lm, cap = IPOPT_MAX_ITER)...)
    catch err
        nothing
    end
    st === nothing && return nothing
    (rows = [merge((iter = st.iter,), ipopt_snapshot(nlp, st, sgn))],
     status = string(st.status), iters = st.iter, time = t,
     lambda0_terminal = NaN, lambda0_min = NaN)
end

function rand_start(fam, j)
    Random.seed!(7000 + 100 * hash(fam.name) % 900 + j)
    xs = fam.xstar; n = length(xs)
    nlp0 = fam.build(copy(fam.starts[1]))
    lv, uv = nlp0.meta.lvar, nlp0.meta.uvar
    x0 = xs .+ 1.2 .* (2 .* rand(n) .- 1)
    clamp.(x0, max.(lv .+ 0.05, -1e6), min.(uv .- 0.05, 1e6))
end

chunk = parse(Int, ARGS[1])
open(joinpath(SW_OUT, "runs_chunk$chunk.csv"), "w") do io
    write(io, RUNS_HDR)
    for (i, fam) in enumerate(REGISTRY)
        (i % 3) + 1 == chunk || continue
        lm = get(fam, :lm, false)
        # --- Sweep A: 5 random starts, tol 1e-6
        for j in 1:5
            x0 = rand_start(fam, j)
            for (label, go) in [("ISMFD", () -> run_ismfd_sweep(fam.build(copy(x0)), 1e-6, 1.0)),
                                ("IPOPT", () -> run_ipopt_final(fam.build(copy(x0)), 1e-6, 1.0; lm))]
                out = go(); out === nothing && continue
                rid = join([fam.name, "A", "s$j", label], "_")
                println(io, runs_csv_row(rid, fam, j, label, 1e-6, out)); flush(io)
            end
            @printf("[c%d] %-22s A s%d done\n", chunk, fam.name, j)
        end
        # --- Sweep B: tolerance ladder, canonical start
        if fam.name in TOLSWEEP
            for tol in (1e-4, 1e-6, 1e-8)
                for (label, go) in [("ISMFD", () -> run_ismfd_sweep(fam.build(copy(fam.starts[1])), tol, 1.0)),
                                    ("IPOPT", () -> run_ipopt_final(fam.build(copy(fam.starts[1])), tol, 1.0; lm))]
                    out = go(); out === nothing && continue
                    rid = join([fam.name, "B", @sprintf("%.0e", tol), label], "_")
                    println(io, runs_csv_row(rid, fam, 0, label, tol, out)); flush(io)
                end
            end
            @printf("[c%d] %-22s B done\n", chunk, fam.name)
        end
    end
end
println("SWEEP-CHUNK$chunk-DONE")
