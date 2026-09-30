# Per-iteration dual-norm recorders for the three runs (ISMFD, and IPOPT with
# and without bound relaxation). Each returns (iters, ynorm, extra) so
# run_all.jl can put all three on one axis, in the figure style of
# [HaeserHinderYe2021].

using LinearAlgebra
include(joinpath(@__DIR__, "waternet.jl"))

# ---------------------------------------------------------------- ISMFD ----------
using ISMFD

"Run ISMFD on the ADNLPModel and return its per-iteration dual trajectory.
Config = the paper's waternet run. NOTE: M_lower matters for the REPORTED
duals here even though the primal trajectory is
M-independent (JE is square nonsingular, so the Step-1 QP returns d≈0 and
reduction does the primal work; the degenerate dual face at d≈0 shifts with
the M·I scaling). M_lower=1e-1 reproduces the paper's ≈0.58 max dual."
function record_ismfd(; max_iter = 5000, eps_stat = 1e-4, eps_feas = 1e-5)
    nlp = waternet_nlp()
    solver = ISMFDSolver(nlp;
        verbose = false, print_iter_details = false,
        max_iter = max_iter, eps_stat = eps_stat, eps_feas = eps_feas, termination = :kkt,
        subproblem_solver  = ClarabelSolver(),
        reduction_solver = ProxLinearSolver(),
        M_lower = 1e-1, adaptive_M = true, β = 1e-3, θ = 500.0)
    res = solve!(solver)
    iters, ynorm, lambda0 = ismfd_dual_trajectory(res)
    return iters, ynorm, (result = res, lambda0 = lambda0)
end

# ---------------------------------------------------------------- IPOPT ----------
using JuMP, Ipopt

# Faithful port of the authors' extraction (shared.jl IPOPT_solver_history):
# re-solve capping max_iter = k for k = 0,1,...,K and read the raw inner
# multipliers after each capped solve.
#   lambda_hat_E_inf = ||mult_g||_inf -- the equality-multiplier norm, the same
#   block as the paper's ||lambda_hat_E||_inf column (the bounds-included
#   max is kept in certify.log as a diagnostic)
# Authors' options: tol=1e-6, max_iter=300, acceptable_iter=99999 (acceptable
# termination disabled), and for "w/o perturb" bound_relax_factor = 0.0;
# "w/ perturb" leaves IPOPT's default (1e-8). No scaling override, no start point.
# This repository runs Ipopt at tol = 1e-4 and constr_viol_tol = 1e-5, the same
# stationarity and feasibility tolerances ISMFD uses here and on CUTEst.
function record_ipopt(; perturb::Bool, max_iter::Int = 60)
    iters = Int[]; ynorm = Float64[]
    for k in 0:max_iter
        m = waternet_jump()
        set_optimizer(m, Ipopt.Optimizer)
        set_silent(m)
        set_optimizer_attribute(m, "max_iter", k)
        set_optimizer_attribute(m, "tol", 1e-4)
        set_optimizer_attribute(m, "constr_viol_tol", 1e-5)
        set_optimizer_attribute(m, "acceptable_iter", 99999)
        perturb || set_optimizer_attribute(m, "bound_relax_factor", 0.0)
        try
            optimize!(m)
        catch
            # a capped solve can throw before populating; record the last known point
        end
        inner = unsafe_backend(m).inner            # Ipopt.IpoptProblem
        yk = norm(inner.mult_g, Inf)
        push!(iters, k); push!(ynorm, yk)
    end
    return iters, ynorm, nothing
end
