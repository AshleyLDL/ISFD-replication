# CUTEst benchmark driver (paper: Table "CUTEst benchmark", Figure "iterations
# scatter"). Runs ONE (problem, reduction, order) cell and writes a one-row CSV.
#
#   REST in {PG, GN, PL}: feasibility-reduction mechanism
#     PG = proximal gradient, GN = regularized Gauss-Newton, PL = prox-linear
#     (PL appears as ProxLin in the paper)
#   ARM  in {fo, sob}:     fo = scalar-regularized formulation, sob = curvature-enhanced variant
#
# Usage:  ARM=fo|sob julia --project=scripts scripts/cutest/run_cutest.jl NAME REST OUTFILE [MAXIT] [TLIM]
# Batch:  sbatch scripts/cutest/run_cutest.sbatch   (SLURM array over data/tasks_cutest_344.txt)
using CUTEst, NLPModels, ISMFD, Printf

function main()
    name    = ARGS[1]
    rest    = ARGS[2]
    outfile = ARGS[3]
    maxit   = length(ARGS) >= 4 ? parse(Int, ARGS[4]) : 50000
    tlim    = length(ARGS) >= 5 ? parse(Float64, ARGS[5]) : 3600.0
    arm     = get(ENV, "ARM", "fo")
    header = "problem,variant,success,status,iterations,time,kkt,infeas,f\n"
    nlp = nothing
    try
        nlp = CUTEstModel{Float64}(name; decode=false)
        # The problem is passed to the solver exactly as given -- no
        # objective rescaling. Setting the env var ISMFD_GMAX opts into
        # Ipopt-style gradient rescaling for experimentation. Even then,
        # the reported residual refers to the problem as given
        # (see src/scaled_nlp.jl).
        gmax = parse(Float64, get(ENV, "ISMFD_GMAX", "Inf"))
        model = isinf(gmax) ? nlp : ScaledNLPModel(nlp; gmax=gmax)
        reduction = rest == "GN" ? GaussNewtonSolver(max_iter=100) :
                      rest == "PG" ? ProximalGradientSolver(max_iter=100) :
                                     ProxLinearSolver(max_iter=100)
        solver = ISMFDSolver(
            model;
            verbose=false, max_iter=maxit, eps_feas=1e-5, eps_stat=1e-4,
            termination=:kkt, M_lower=1e-1, β=1e-3, θ=500.0, adaptive_M=true, feas_slack=0.0, time_limit_seconds=tlim,
            subproblem_solver=ClarabelSolver(), reduction_solver=reduction,
            second_order=(arm == "sob"), curvature_normalize=:fritzjohn,
        )
        result = solve!(solver)
        last = isempty(result.history) ? nothing : result.history[end]
        kkt = last === nothing ? NaN : last.kkt_residual
        infeas = last === nothing ? NaN : last.infeas_trial
        status = string(result.status)
        success = result.success && infeas <= 1e-5 && kkt <= 1e-4
        open(outfile, "w") do io
            write(io, header)
            @printf(io, "%s,%s,%s,%s,%d,%.1f,%.6e,%.6e,%.6e\n",
                name, rest * "-" * arm, success, status, result.iterations,
                result.elapsed_time, kkt, infeas, result.f_val / obj_scale(model))
        end
        println("DONE $name $rest-$arm success=$success iters=$(result.iterations)")
    catch e
        open(outfile, "w") do io
            write(io, header)
            msg = first(replace(sprint(showerror, e), r"[,\n]" => ";"), 200)
            write(io, "$name,$rest-$arm,false,ERROR,0,NaN,NaN,NaN,$msg\n")
        end
        println("ERROR $name $rest-$arm: $e")
    finally
        nlp !== nothing && finalize(nlp)
    end
end
main()
