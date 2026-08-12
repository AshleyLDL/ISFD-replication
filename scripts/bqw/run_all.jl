# Multiplier-behavior comparison on Examples 1.1 (P1) and 1.2 (P2) of
#   J. R. Birge, L. Qi, Z. Wei, "A variant of the Topkis-Veinott method for
#   solving inequality constrained optimization problems", Appl. Math. Optim.
#   41 (2000) 309-330  [Birge2000 in docs/references.bib]:
#   BQW Algorithm 1  |  ISMFD  |  Ipopt (w/ and w/o bound relaxation)
#
# P1 has NO KKT point (unique FJ point (0,0,0)); P2's unique solution (0,0,0)
# is FJ-not-KKT while a spurious KKT point sits at (-1,1,0).
#
# Writes:
#   results/bqw/trajectories.csv  (problem, solver, iter, y_kkt, tau_fj)
#   results/bqw/summary.csv       (final point, f0, status, tail-max multiplier)
#
# Run:  julia --project=scripts scripts/bqw/run_all.jl

using LinearAlgebra, Printf
include(joinpath(@__DIR__, "problems.jl"))
include(joinpath(@__DIR__, "bqw.jl"))

const RESULTS = joinpath(@__DIR__, "..", "..", "results", "bqw")
mkpath(RESULTS)

# max over the last 20% of iterations (waternet/Table-1 convention)
tail_max(y) = isempty(y) ? NaN :
    maximum(v -> isfinite(v) ? v : NaN, @view y[max(1, ceil(Int, 0.8 * length(y))):end])

# ---------------------------------------------------------------- BQW ------------
function record_bqw(p::RawProblem; kwargs...)
    res = bqw_solve(p; kwargs...)
    iters = [h.iter for h in res.history]
    ykkt  = [h.ykkt for h in res.history]
    tau   = [h.u0 for h in res.history]
    chidev = maximum(h -> abs(h.chi - 1), res.history)
    return iters, ykkt, tau, (x = res.x, status = res.status, chidev = chidev,
                              f0 = p.f0(res.x))
end

# ---------------------------------------------------------------- ISMFD ----------
using ISMFD

function record_ismfd(p::RawProblem; max_iter = 2000, eps = 1e-8)
    nlp = adnlp(p)
    solver = ISMFDSolver(nlp;
        verbose = false, print_iter_details = false,
        max_iter = max_iter, ε = eps, termination = :kkt,
        subproblem_solver  = ClarabelSolver(),
        restoration_solver = ProxLinearSolver(),
        M_lower = 1e-6, β = 1e-3, θ = 1000.0, κ = 1e-1)
    res = solve!(solver)
    h = res.history
    iters = [it.iter for it in h]
    tau   = [it.lambda0_bar for it in h]
    ykkt  = map(h) do it
        it.lambda0_bar > 1e-14 ? maximum(abs, it.lambdaI_bar ./ it.lambda0_bar) : Inf
    end
    return iters, ykkt, tau, (x = res.x, status = res.status, f0 = p.f0(res.x))
end

# ---------------------------------------------------------------- IPOPT ----------
using Ipopt

# Waternet recorders.jl pattern: capped max_iter re-solves, raw inner multipliers.
function record_ipopt(p::RawProblem; perturb::Bool, max_iter::Int = 100)
    iters = Int[]; ynorm = Float64[]
    local xfin, stat
    for k in 0:max_iter
        m, xv = jump_model(p)
        set_optimizer(m, Ipopt.Optimizer)
        set_silent(m)
        set_optimizer_attribute(m, "max_iter", k)
        set_optimizer_attribute(m, "tol", 1e-8)
        set_optimizer_attribute(m, "acceptable_iter", 99999)
        perturb || set_optimizer_attribute(m, "bound_relax_factor", 0.0)
        try
            optimize!(m)
        catch
        end
        inner = unsafe_backend(m).inner
        yk = isempty(inner.mult_g) ? 0.0 : norm(inner.mult_g, Inf)
        push!(iters, k); push!(ynorm, yk)
        if k == max_iter
            xfin = value.(xv)
            stat = termination_status(m)
        end
    end
    # uncapped solve for the honest terminal status / point
    m, xv = jump_model(p)
    set_optimizer(m, Ipopt.Optimizer)
    set_silent(m)
    set_optimizer_attribute(m, "tol", 1e-8)
    set_optimizer_attribute(m, "acceptable_iter", 99999)
    perturb || set_optimizer_attribute(m, "bound_relax_factor", 0.0)
    try
        optimize!(m)
        xfin = value.(xv)
        stat = termination_status(m)
    catch
    end
    tau = fill(NaN, length(iters))   # Ipopt has no FJ objective multiplier
    return iters, ynorm, tau, (x = xfin, status = stat, f0 = p.f0(xfin))
end

# ---------------------------------------------------------------- driver ---------
function main()
    traj = open(joinpath(RESULTS, "trajectories.csv"), "w")
    summ = open(joinpath(RESULTS, "summary.csv"), "w")
    println(traj, "problem,solver,iter,y_kkt,tau_fj")
    println(summ, "problem,solver,iterations,x1,x2,x3,f0,tail_max_y,final_tau,status")

    for p in (P1, P2)
        runs = []
        println(">>> $(p.name): BQW Algorithm 1")
        it, y, tau, ex = record_bqw(p)
        @printf("    status=%s  x=(%.3g, %.3g, %.3g)  f0=%.3g  iters=%d  chidev=%.1e\n",
                ex.status, ex.x..., ex.f0, length(it), ex.chidev)
        push!(runs, ("BQW", it, y, tau, ex))

        println(">>> $(p.name): ISMFD")
        it, y, tau, ex = record_ismfd(p)
        @printf("    status=%s  x=(%.3g, %.3g, %.3g)  f0=%.3g  iters=%d\n",
                ex.status, ex.x..., ex.f0, length(it))
        push!(runs, ("ISMFD", it, y, tau, ex))

        for perturb in (false, true)
            name = perturb ? "Ipopt w/ perturb" : "Ipopt w/o perturb"
            println(">>> $(p.name): $name")
            it, y, tau, ex = record_ipopt(p; perturb = perturb)
            @printf("    status=%s  x=(%.3g, %.3g, %.3g)  f0=%.3g\n",
                    ex.status, ex.x..., ex.f0)
            push!(runs, (name, it, y, tau, ex))
        end

        for (name, it, y, tau, ex) in runs
            for j in eachindex(it)
                @printf(traj, "%s,%s,%d,%.16g,%.16g\n",
                        p.name, name, it[j], y[j], tau[j])
            end
            @printf(summ, "%s,%s,%d,%.10g,%.10g,%.10g,%.10g,%.6g,%.6g,%s\n",
                    p.name, name, length(it), ex.x..., ex.f0,
                    tail_max(y), isempty(tau) ? NaN : tau[end], ex.status)
        end
    end
    close(traj); close(summ)
    println("\nWrote ", joinpath(RESULTS, "trajectories.csv"))
    println("Wrote ", joinpath(RESULTS, "summary.csv"))
end

main()
