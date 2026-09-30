# lambda0_sweep.jl -- 56-start ISMFD sweep on the drinking-water problem,
# reselect_multipliers OFF vs ON (112 solves total).
#
# Per-run CSV row:
#   flag, start_label, iterations, status, lambda0_final, lambda0_min,
#   lambda_hat_E_inf, lambda_hat_E_2, h1_err, infeas_final, fallbacks
#
# lambda_hat_E_inf = maximum(abs, lambdaE_bar ./ lambda0_bar) at the final
#                    iterate (Inf if lambda0_bar <= 1e-12) -- the paper's
#                    ||lambda_hat_E||_inf;
# lambda_hat_E_2   = Euclidean norm of the same KKT-scaled equality-multiplier
#                    vector (same 1e-12 guard).
# fallbacks   = delta of ISMFD.RESELECT_FALLBACK_COUNT[] across the run (-1 if
#               the counter is not accessible).

using Printf
using Random
using LinearAlgebra
using NLPModels
using ADNLPModels
using ISMFD

const RESULT_DIR = joinpath(@__DIR__, "..", "..", "results", "waternet")
mkpath(RESULT_DIR)
const CSV_PATH  = joinpath(RESULT_DIR, "lambda0_sweep.csv")
const DONE_PATH = joinpath(RESULT_DIR, "lambda0_sweep.done")
isfile(DONE_PATH) && rm(DONE_PATH)

# ---------------------------------------------------------------------------
# Problem: include waternet/waternet.jl if possible (it has top-level
# `using JuMP`); otherwise inline the ADNLPModels-only definition.
# ---------------------------------------------------------------------------
const WATERNET_SOURCE = Ref("include")
try
    include(joinpath(@__DIR__, "waternet.jl"))
    @assert isdefined(Main, :waternet_nlp)
catch err
    WATERNET_SOURCE[] = "inline"
    @warn "include(waternet/waternet.jl) failed; using inline waternet_nlp" err
    global THETA_IN = 1.8
    global ploss_in(x) = sign(x) * abs(x)^THETA_IN
    @eval function waternet_nlp(; x0 = fill(1e-2, 6))
        f(v) = v[4]
        function c(v)
            x1, x2, x3, h1, h2, h3 = v
            return [x1 + x2 - 1.0,
                    x1 + x3 - 0.5,
                    x2 - 0.5,
                    ploss_in(x1) - h1 + h2,
                    ploss_in(x2) - h1 + h3,
                    ploss_in(x3) - h2 + h3]
        end
        lvar = zeros(6); uvar = fill(Inf, 6)
        lcon = zeros(6); ucon = zeros(6)
        return ADNLPModel(f, x0, lvar, uvar, c, lcon, ucon; name = "waternet")
    end
end
println("waternet_nlp source: ", WATERNET_SOURCE[])

# ---------------------------------------------------------------------------
# Starts: 50 random (drawn ONCE, shared by both flag settings) + 6 structured.
# ---------------------------------------------------------------------------
rng = MersenneTwister(20260710)
starts = Vector{Tuple{String, Vector{Float64}}}()
for i in 1:50
    push!(starts, (@sprintf("rand%02d", i), 2 .* rand(rng, 6)))
end
push!(starts, ("small_pos",  fill(1e-2, 6)))
push!(starts, ("zeros",      zeros(6)))
push!(starts, ("interior",   [0.5, 0.5, 0.25, 0.3, 0.1, 0.1]))
push!(starts, ("ray_small",  [0.5, 0.5, 0.0, 0.5^1.8 + 0.5, 0.5, 0.5]))
push!(starts, ("ray_big",    [0.5, 0.5, 0.0, 0.5^1.8 + 2.0, 2.0, 2.0]))
push!(starts, ("wrong_pipe", [0.0, 0.0, 5.0, 0.0, 0.0, 0.0]))
@assert length(starts) == 56

const H1_STAR = 0.5^1.8

fallback_count() = isdefined(ISMFD, :RESELECT_FALLBACK_COUNT) ?
                   ISMFD.RESELECT_FALLBACK_COUNT[] : nothing

function run_one(flag::Bool, x0::Vector{Float64})
    nlp = waternet_nlp(x0 = copy(x0))
    solver = ISMFDSolver(nlp;
        verbose = false,
        print_iter_details = false,
        max_iter = 5000,
        eps_stat = 1e-4, eps_feas = 1e-5,
        termination = :kkt,
        subproblem_solver = ClarabelSolver(),
        reduction_solver = ProxLinearSolver(),
        M_lower = 1e-1,
        adaptive_M = true,
        β = 1e-3,
        θ = 500.0,
        reselect_multipliers = flag,
    )
    c0 = fallback_count()
    result = solve!(solver)
    c1 = fallback_count()
    fb = (c0 === nothing || c1 === nothing) ? -1 : (c1 - c0)

    hist = result.history
    lam0_final = hist[end].lambda0_bar
    lam0_min   = minimum(h.lambda0_bar for h in hist)
    lamE       = hist[end].lambdaE_bar
    if lam0_final <= 1e-12
        ynorm = Inf
        y2    = Inf
    else
        yvec  = lamE ./ lam0_final
        ynorm = isempty(yvec) ? 0.0 : maximum(abs, yvec)
        y2    = norm(yvec, 2)
    end
    x = result.x
    cviol  = maximum(abs, cons(nlp, x))
    bviol  = maximum(max.(-x, 0.0))
    infeas = max(cviol, bviol)
    h1_err = abs(x[4] - H1_STAR)
    return (iterations = result.iterations, status = String(result.status),
            lam0_final = lam0_final, lam0_min = lam0_min,
            ynorm = ynorm, y2 = y2, h1_err = h1_err, infeas = infeas,
            fallbacks = fb)
end

open(CSV_PATH, "w") do io
    println(io, "flag,start_label,iterations,status,lambda0_final,lambda0_min,lambda_hat_E_inf,lambda_hat_E_2,h1_err,infeas_final,fallbacks")
    for flag in (false, true)
        for (label, x0) in starts
            t0 = time()
            row = try
                r = run_one(flag, x0)
                @sprintf("%s,%s,%d,%s,%s,%s,%s,%s,%s,%s,%d",
                    flag ? "on" : "off", label, r.iterations, r.status,
                    repr(r.lam0_final), repr(r.lam0_min), repr(r.ynorm),
                    repr(r.y2), repr(r.h1_err), repr(r.infeas), r.fallbacks)
            catch err
                @warn "run failed" flag label err
                @sprintf("%s,%s,-1,EXCEPTION:%s,NaN,NaN,NaN,NaN,NaN,NaN,-1",
                    flag ? "on" : "off", label,
                    replace(string(typeof(err)), "," => ";"))
            end
            println(io, row)
            flush(io)
            @printf("[%s] %-10s  %6.1fs  %s\n", flag ? "on " : "off", label,
                    time() - t0, row)
            flush(stdout)
        end
    end
end

open(DONE_PATH, "w") do io
    println(io, "done waternet_source=", WATERNET_SOURCE[])
end
println("SWEEP COMPLETE -> ", CSV_PATH)
