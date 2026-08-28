# Full 60-instance run of the frozen stable-core manifest (user-approved
# extension of the smoke phase). Decisive configuration: one frozen start,
# tol 1e-6, 200k-iteration budget (the E5/P4 transient scale), 900 s cap.
# ISMFD itself is UNCHANGED (registered configuration, first-order arm).
#
#   julia --project=scripts scripts/degenerate/stable_core_full60.jl

using Printf, LinearAlgebra, NLPModels

include(joinpath(@__DIR__, "harness.jl"))
include(joinpath(@__DIR__, "stable_core_families.jl"))
include(joinpath(@__DIR__, "stable_core_dual_diagnostics.jl"))

const F60_OUT  = joinpath(@__DIR__, "..", "..", "results", "degenerate",
                          "stable_core", "full60")
const F60_TRAJ = joinpath(F60_OUT, "traj")
mkpath(F60_TRAJ)

function run_one(t)
    nlp = t.build(copy(t.starts[1]))
    solver = ISMFDSolver(nlp; verbose = false, max_iter = 200000,
        eps_feas = 1e-6, eps_stat = 1e-6, termination = :kkt,
        M_lower = 1e-1, β = 1e-3, θ = 500.0, adaptive_M = true,
        feas_slack = 0.0, time_limit_seconds = 900.0,
        subproblem_solver = ClarabelSolver(),
        restoration_solver = ProximalGradientSolver(max_iter = 100),
        second_order = false, curvature_normalize = :fritzjohn)
    ts = @elapsed res = ISMFD.solve!(solver)
    return nlp, res, ts
end

insts = ALL_STABLE_CORE()
open(joinpath(F60_OUT, "runs.csv"), "w") do io
    write(io, RUNS_HDR)
    diagio = open(joinpath(F60_OUT, "dual_diagnostics.md"), "w")
    println(diagio, "# Offline dual diagnostics — full 60-instance run\n")
    for t in insts
        nlp, res, ts = run_one(t)
        H = res.history
        e = H[end]
        y_fj = ISMFD.nlp_constraint_multipliers(nlp, e.lambdaI_raw, e.lambdaE_raw)
        yk = e.lambda0_raw > 0 ? y_fj ./ e.lambda0_raw : fill(Inf, length(y_fj))
        kn = e.lambda0_raw > 0 ? norm(yk, Inf) : Inf
        row = merge((iter = e.iter,),
              traj_row(nlp, e.x_trial, yk;
                       lambda0_bar = e.lambda0_bar,
                       cons_mult = norm(vcat(e.lambdaI_bar, e.lambdaE_bar), Inf),
                       kkt_norm = kn))
        lam0s = [h.lambda0_bar for h in H]
        Mend = e.M; dend = e.dnorm
        out = (rows = [row], status = string(res.status),
               iters = res.iterations, time = ts,
               lambda0_terminal = lam0s[end], lambda0_min = minimum(lam0s))
        println(io, runs_csv_row(t.id, t, 1, "ISMFD", 1e-6, out)); flush(io)
        # compact per-run trajectory (10 checkpoints incl. M and step norm)
        open(joinpath(F60_TRAJ, t.id * ".csv"), "w") do tio
            println(tio, "iter,lambda0_bar,kkt,M,dnorm")
            for k in unique(round.(Int, range(1, length(H), length = 10)))
                h = H[k]
                @printf(tio, "%d,%.6e,%.6e,%.6e,%.6e\n",
                        h.iter, h.lambda0_bar, h.kkt_residual, h.M, h.dnorm)
            end
        end
        # dual diagnostics at 3 checkpoints
        println(diagio, "## $(t.id) ($(out.status), $(out.iters) it)")
        println(diagio, "| iter | r_FJ | λ̄0 rep | m_rep | λ̄0_max | m_min | Q | verdict |")
        println(diagio, "|---|---|---|---|---|---|---|---|")
        for k in unique(round.(Int, range(1, length(H), length = 3)))
            d = dual_diagnostics_at(nlp, t.row_kind, H[k])
            @printf(diagio, "| %d | %.1e | %.3f | %s | %.3f | %s | %s | %s |\n",
                    d.iter, d.r_fj, d.lam0bar_rep,
                    isfinite(d.m_rep) ? @sprintf("%.2e", d.m_rep) : "Inf",
                    d.lam0bar_max,
                    isfinite(d.m_min) ? @sprintf("%.2e", d.m_min) : "Inf",
                    isfinite(d.Q) ? @sprintf("%.2f", d.Q) : "Inf",
                    d.verdict)
        end
        println(diagio)
        @printf("%-14s %-12s it=%-7d %.0fs feas=%.1e stat=%.1e λ̄0=%.4f ‖y‖=%.2e M=%.1e ‖d‖=%.1e\n",
                t.id, out.status, out.iters, ts, row.feas, row.stat,
                e.lambda0_bar, row.kkt_rescaled_norm, Mend, dend)
    end
    close(diagio)
end
println("FULL60-DONE")
