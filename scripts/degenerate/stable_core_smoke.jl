# Phase B: focused smoke experiment on the FROZEN stable-core manifest.
#
#   julia --project=scripts scripts/degenerate/stable_core_smoke.jl
#
# Stratified subset (fixed BEFORE running): one instance from every positive
# template (P7 contributes both the n=20 high-dimensional and the
# mixed-scale instance), one Tier-I control, one Tier-II trap control, one
# Tier-III control. ISMFD runs with the repository's registered
# configuration (harness build_ismfd -- UNCHANGED algorithm, parameters,
# stopping rule, normalization), one frozen deterministic start, tol 1e-6.
# Offline dual diagnostics run afterwards at ~5 checkpoints per run.
#
# The full randomized multi-tolerance sweep is NOT launched here. To launch
# it later (after smoke review):
#   julia --project=scripts scripts/degenerate/stable_core_smoke.jl full

using Printf, LinearAlgebra, NLPModels

include(joinpath(@__DIR__, "harness.jl"))                 # build_ismfd etc.
include(joinpath(@__DIR__, "stable_core_families.jl"))
include(joinpath(@__DIR__, "stable_core_dual_diagnostics.jl"))

const SCS_OUT  = joinpath(@__DIR__, "..", "..", "results", "degenerate", "stable_core")
const SCS_TRAJ = joinpath(SCS_OUT, "smoke_traj")
mkpath(SCS_TRAJ)

SMOKE_IDS = ["P1_1", "P2_1", "P3_1", "P4_1", "P5_1", "P6_1",
             "P7_4",   # n = 20, high-dimensional
             "P7_6",   # mixed scales 1e-3 / 1 / 1e3 (certified)
             "P8_1",
             "ctrl_I_1", "ctrl_trap_1", "ctrl_III_1"]

FULL_MODE = !isempty(ARGS) && ARGS[1] == "full"
if FULL_MODE
    error("The full sweep is deliberately not launched from this task. " *
          "Review the smoke results first, then implement/enable the full " *
          "grid (all 60 instances x >= 2 starts x tol in {1e-4,1e-6,1e-8}).")
end

insts = Dict(t.id => t for t in ALL_STABLE_CORE())
sgn = 1.0     # multiplier sign calibrated +1 for ISMFD (pilot calibration)

open(joinpath(SCS_OUT, "smoke_runs.csv"), "w") do io
    write(io, RUNS_HDR)
    diagio = open(joinpath(SCS_OUT, "dual_diagnostics.md"), "w")
    println(diagio, "# Offline dual diagnostics (smoke runs)\n")
    println(diagio, "m_rep = 1/λ̄0 - 1; m_min = min certificate functional; ",
            "Q = m_rep / max(m_min, 1e-14); λ̄0_max from D1.\n")
    for id in SMOKE_IDS
        t = insts[id]
        nlp = t.build(copy(t.starts[1]))
        solver = build_ismfd(nlp, 1e-6)
        tsec = @elapsed res = ISMFD.solve!(solver)
        rows = NamedTuple[]
        for e in res.history
            y_fj = ISMFD.nlp_constraint_multipliers(nlp, e.lambdaI_raw, e.lambdaE_raw)
            y_kkt = e.lambda0_raw > 0 ? sgn .* y_fj ./ e.lambda0_raw :
                    fill(Inf, length(y_fj))
            kn = e.lambda0_raw > 0 ? norm(y_kkt, Inf) : Inf
            cm = norm(vcat(e.lambdaI_bar, e.lambdaE_bar), Inf)
            push!(rows, merge((iter = e.iter,),
                  traj_row(nlp, e.x_trial, y_kkt;
                           lambda0_bar = e.lambda0_bar, cons_mult = cm,
                           kkt_norm = kn)))
        end
        lam0s = [e.lambda0_bar for e in res.history]
        out = (rows = rows, status = string(res.status),
               iters = res.iterations, time = tsec,
               lambda0_terminal = isempty(lam0s) ? NaN : lam0s[end],
               lambda0_min = isempty(lam0s) ? NaN : minimum(lam0s))
        println(io, runs_csv_row(id * "_smoke", t, 1, "ISMFD", 1e-6, out))
        flush(io)
        write_traj(joinpath(SCS_TRAJ, id * ".csv"), rows)
        # ---- offline dual diagnostics at <=5 checkpoints
        H = res.history
        ks = unique(clamp.(round.(Int, range(1, length(H), length = 5)),
                           1, length(H)))
        println(diagio, "## $id  ($(out.status), $(out.iters) it)\n")
        println(diagio, "| iter | r_FJ | λ̄0 rep | m_rep | λ0_max | λ̄0_max | m_min | Q | verdict |")
        println(diagio, "|---|---|---|---|---|---|---|---|---|")
        for k in ks
            d = dual_diagnostics_at(nlp, t.row_kind, H[k])
            @printf(diagio, "| %d | %.1e | %.3f | %s | %.3f | %.3f | %s | %s | %s |\n",
                    d.iter, d.r_fj, d.lam0bar_rep,
                    isfinite(d.m_rep) ? @sprintf("%.2e", d.m_rep) : "Inf",
                    d.lam0_max, d.lam0bar_max,
                    isfinite(d.m_min) ? @sprintf("%.2e", d.m_min) : "Inf",
                    isfinite(d.Q) ? @sprintf("%.2f", d.Q) : "Inf",
                    d.verdict)
        end
        println(diagio)
        last = rows[end]
        @printf("%-12s %-12s it=%-5d feas=%.1e stat=%.1e λ̄0=%.3f ‖y‖=%.2e\n",
                id, out.status, out.iters, last.feas, last.stat,
                out.lambda0_terminal, last.kkt_rescaled_norm)
    end
    close(diagio)
end
println("SMOKE-DONE")
