# Anchor test: the cleaned solver must reproduce the campaign rows --
# iteration counts and verdicts exactly on any platform; residual digits
# exactly on the campaign's Linux x86-64 nodes (last digits are
# platform-dependent).
# READING6 (PG, scalar):  campaign record = 808 iterations, kkt 9.943276e-05.
# TRO3X3  (PL, curvature): campaign record = 608 iterations, kkt 9.868784e-05.
using CUTEst, NLPModels, ISMFD, Printf
function run_anchor(name, rest, arm; maxit=50000, tlim=3600.0)
    nlp = CUTEstModel{Float64}(name; decode=false)
    try
        restoration = rest == "PG" ? ProximalGradientSolver(max_iter=100) :
                      rest == "GN" ? GaussNewtonSolver(max_iter=100) :
                                     ProxLinearSolver(max_iter=100)
        solver = ISMFDSolver(nlp;
            verbose=false, max_iter=maxit, eps_feas=1e-5, eps_stat=1e-4,
            termination=:kkt, M_lower=1e-1, β=1e-3, θ=500.0, adaptive_M=true, feas_slack=0.0, time_limit_seconds=tlim,
            subproblem_solver=ClarabelSolver(), restoration_solver=restoration,
            second_order=(arm == "sob"), curvature_normalize=:fritzjohn)
        r = solve!(solver)
        last = r.history[end]
        @printf("%s %s-%s: success=%s iters=%d kkt=%.6e infeas=%.3e f=%.10e\n",
            name, rest, arm, r.success, r.iterations, last.kkt_residual,
            last.infeas_trial, r.f_val)
    finally
        finalize(nlp)
    end
end
run_anchor("READING6", "PG", "fo")
run_anchor("TRO3X3", "PL", "sob")
println("ANCHORS-DONE")
