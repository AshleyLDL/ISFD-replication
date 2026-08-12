# P2 certification test: start every solver AT the paper's unique global
# solution x* = (0,0,0) (an isolated feasible point, FJ-not-KKT) and see who
# recognizes it as a solution.
#   Run:  julia --project=scripts scripts/bqw/origin_start.jl

using LinearAlgebra, Printf
include(joinpath(@__DIR__, "problems.jl"))
include(joinpath(@__DIR__, "bqw.jl"))

const P2o = RawProblem(P2.name, P2.f0, P2.g0, P2.fI, P2.JI,
                       [0.0, 0.0, 0.0], P2.xstar)

println("=== BQW Algorithm 1 from (0,0,0) ===")
res = bqw_solve(P2o; max_iter = 10)
h = res.history[end]
@printf("status=%s after %d iter(s); x=(%.3g, %.3g, %.3g)\n",
        res.status, length(res.history), res.x...)
@printf("subproblem: ||d||=%.2e  v=%.2e  =>  FJ multipliers u0=%.4f  uI=(%.4f, %.4f)\n",
        h.dnorm, h.v, h.u0, h.uI...)

println("\n=== ISMFD from (0,0,0), termination=:fj ===")
using ISMFD
nlp = adnlp(P2o)
solver = ISMFDSolver(nlp; verbose=false, print_iter_details=false,
    max_iter=200, ε=1e-8, termination=:fj,
    subproblem_solver=ClarabelSolver(), restoration_solver=ProxLinearSolver(),
    M_lower=1e-6, β=1e-3, θ=1000.0, κ=1e-1)
r = solve!(solver)
it = r.history[end]
@printf("status=%s after %d iter(s); x=(%.3g, %.3g, %.3g)\n",
        r.status, length(r.history), r.x...)
@printf("lambda0_bar=%.4f  lambdaI_bar=(%.4f, %.4f)  r_fj=%.2e  kkt_residual=%.2e\n",
        it.lambda0_bar, it.lambdaI_bar..., it.r_fj, it.kkt_residual)

println("\n=== Ipopt from (0,0,0) ===")
using JuMP, Ipopt
for perturb in (false, true)
    m, xv = jump_model(P2o)
    set_optimizer(m, Ipopt.Optimizer)
    set_silent(m)
    set_optimizer_attribute(m, "tol", 1e-8)
    set_optimizer_attribute(m, "acceptable_iter", 99999)
    perturb || set_optimizer_attribute(m, "bound_relax_factor", 0.0)
    optimize!(m)
    inner = unsafe_backend(m).inner
    @printf("%-18s status=%s  x=(%.3g, %.3g, %.3g)  f0=%.4g  ||mult||=%.3g  iters=%d\n",
            perturb ? "w/ perturb:" : "w/o perturb:",
            termination_status(m), value.(xv)...,
            objective_value(m), norm(inner.mult_g, Inf),
            barrier_iterations(m))
end
