# Degenerate drinking-water network experiment (Haeser-Hinder-Ye instance;
# paper: Table "drinking-water" and the dual-trajectory discussion). MFCQ fails
# at the optimum, the multiplier set is unbounded, and interior-point methods
# let ||y||_inf blow up; ISMFD keeps bounded multipliers.
#
# Runs ISMFD and IPOPT (with and without bound relaxation).
#
# Writes (repo-level):
#   results/waternet/dual_trajectories.csv   (one row per solver and iteration; lambda_hat_E_inf = ||lambda_hat_E||_inf)
#   results/waternet/summary.csv             (per-solver roll-up: recorded iterations, tail-max dual)
#
# Run:  julia --project=scripts scripts/waternet/run_all.jl
include(joinpath(@__DIR__, "recorders.jl"))
using Printf

const RESULTS = joinpath(@__DIR__, "..", "..", "results", "waternet")
mkpath(RESULTS)

# max dual over the last 20% of recorded iterations
tail_max(ynorm) = isempty(ynorm) ? NaN :
    maximum(v -> isfinite(v) ? v : NaN,
            @view ynorm[max(1, ceil(Int, 0.8 * length(ynorm))):end])

function main()
    runs = Tuple{String, Vector{Int}, Vector{Float64}}[]

    println("[1] ISMFD ...")
    i_it, i_y, i_extra = record_ismfd()
    push!(runs, ("ISMFD", i_it, i_y))
    res = i_extra.result
    @printf("    status=%s  iters=%d  h1=%.10f  lambda0_bar=%.4f  tail-max ||y||=%.4f\n",
            res.status, length(i_it), res.x[4], i_extra.lambda0[end], tail_max(i_y))
    # sanity anchor against the analytic optimum h1* = 0.5^1.8
    h1err = abs(res.x[4] - 0.5^1.8)
    h1err <= 1e-4 || @warn "ISMFD h1 deviates from analytic optimum" h1err

    println("[2] IPOPT (w/o perturb) ...")
    p0_it, p0_y, _ = record_ipopt(perturb = false)
    push!(runs, ("Ipopt w/o perturb", p0_it, p0_y))

    println("[3] IPOPT (w/ perturb) ...")
    p1_it, p1_y, _ = record_ipopt(perturb = true)
    push!(runs, ("Ipopt w/ perturb", p1_it, p1_y))

    open(joinpath(RESULTS, "dual_trajectories.csv"), "w") do io
        println(io, "solver,iter,lambda_hat_E_inf")
        for (name, its, ys) in runs, j in eachindex(its)
            @printf(io, "%s,%d,%.16g\n", name, its[j], ys[j])
        end
    end
    open(joinpath(RESULTS, "summary.csv"), "w") do io
        println(io, "solver,iterations,max_dual")
        println("\nSummary (max dual = ||lambda_hat_E||_inf over last 20% of iterations):")
        for (name, its, ys) in runs
            @printf(io, "%s,%d,%.6g\n", name, length(its), tail_max(ys))
            @printf("  %-18s  iters=%-4d  max_dual=%.6g\n", name, length(its), tail_max(ys))
        end
    end
    println("Wrote results to ", abspath(RESULTS))
end

main()
