# Anchor test: the cleaned solver must reproduce the campaign bit-for-bit.
# READING6 (PG, first-order): campaign record = 498 iterations, kkt 9.963044e-05.
using CUTEst, NLPModels, ISMFD, Printf
function run_anchor(name, rest, arm; maxit=50000, tlim=3600.0)
    nlp = CUTEstModel{Float64}(name; decode=false)
    try
        snlp = ScaledNLPModel(nlp, 1.0)
        restoration = rest == "PG" ? ProximalGradientSolver(max_iter=100) :
                      rest == "GN" ? GaussNewtonSolver(max_iter=100) :
                                     ProxLinearSolver(max_iter=100)
        solver = ISMFDSolver(snlp;
            verbose=false, max_iter=maxit, eps_feas=1e-5, eps_stat=1e-4,
            termination=:kkt, M_lower=1e-1, β=1e-3, θ=500.0, κ=1e-1,
            adaptive_M=true, feas_slack=0.0, time_limit_seconds=tlim,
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
