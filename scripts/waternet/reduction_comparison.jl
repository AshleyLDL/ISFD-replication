# Which feasibility-reduction routine drives the water-network result?
#
# The paper's table takes its ProxLin row from certify.jl and its PG and GN
# rows from the eps_feas = 1e-5 rows written here. This script runs the same
# configuration with each of the three reduction routines, at eps_feas = 1e-5
# and 1e-6, so the multiplier bound can be checked against the choice of routine. The problem starts infeasible (||c(w0)||_2 = 1.196),
# so unlike the QCQP family the reduction step does the primal work here
# and the choice is not vacuous.
#
# Writes (repo-level):
#   results/waternet/reduction_comparison.csv
#
# Run:  julia --project=scripts scripts/waternet/reduction_comparison.jl
include(joinpath(@__DIR__, "waternet.jl"))
using ISFD, NLPModels, LinearAlgebra, Printf

const RESULTS = joinpath(@__DIR__, "..", "..", "results", "waternet")
mkpath(RESULTS)

const H1STAR = WATERNET_XSTAR[4]          # analytic optimum h1* = 0.5^THETA

# Same shared residual the table's last column reports (see certify.jl): the
# solver's own machinery at lambda0 = 1 and the returned equality multipliers,
# better of the two sign conventions.
function shared_rprox(v, y)
    sol = ISFDSolver(waternet_nlp(); verbose = false, print_iter_details = false,
        max_iter = 1, eps_stat = 1e-4, eps_feas = 1e-5, termination = :kkt,
        subproblem_solver  = ClarabelSolver(),
        reduction_solver = ProxLinearSolver(),
        M_lower = 1e-1, adaptive_M = true, β = 1e-3, θ = 500.0)
    return minimum(s -> ISFD.raw_residual(sol, v, 1.0, Float64[], s .* y), (1.0, -1.0))
end

function run_one(reduction; eps_feas = 1e-5, eps_stat = 1e-4, max_iter = 5000)
    nlp = waternet_nlp()
    solver = ISFDSolver(nlp;
        verbose = false, print_iter_details = false,
        max_iter = max_iter, eps_stat = eps_stat, eps_feas = eps_feas,
        termination = :kkt,
        subproblem_solver  = ClarabelSolver(),
        reduction_solver = reduction,
        M_lower = 1e-1, adaptive_M = true, β = 1e-3, θ = 500.0)
    res = solve!(solver)
    h = res.history[end]
    v = res.x
    y = h.lambdaE_bar ./ h.lambda0_bar          # KKT-scaled equality multipliers
    return (status = res.status, iters = res.iterations,
            ynorm = norm(y, Inf), h1err = abs(v[4] - H1STAR),
            infeas = norm(cons(nlp, v)), rprox = shared_rprox(v, y),
            lambda0 = h.lambda0_bar,
            reduction_calls = count(r -> r.reduction_called, res.history),
            reduction_steps = sum(r -> r.reduction_steps, res.history))
end

function main()
    routines = (("ProxLin", ProxLinearSolver()),
                ("PG",      ProximalGradientSolver()),
                ("GN",      GaussNewtonSolver()))
    out = joinpath(RESULTS, "reduction_comparison.csv")
    open(out, "w") do io
        println(io, "reduction,eps_feas,status,iterations,lambda_hat_E_inf,h1_err,",
                    "infeas,r_prox,lambda0_bar,reduction_calls,reduction_steps")
        for eps_feas in (1e-5, 1e-6), (name, red) in routines
            r = run_one(red; eps_feas = eps_feas)
            @printf(io, "%s,%.0e,%s,%d,%.6e,%.6e,%.6e,%.6e,%.6f,%d,%d\n",
                    name, eps_feas, r.status, r.iters, r.ynorm, r.h1err,
                    r.infeas, r.rprox, r.lambda0, r.reduction_calls, r.reduction_steps)
            @printf("%-8s eps_feas=%.0e  %-12s %5d it  ||lambda_hat_E||inf=%.3e  infeas=%.3e  r_prox=%.3e\n",
                    name, eps_feas, r.status, r.iters, r.ynorm, r.infeas, r.rprox)
            flush(stdout)
        end
    end
    println("\nwrote ", out)
end

main()
