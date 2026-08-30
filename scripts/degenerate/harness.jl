# Run one (instance, start, tolerance) cell with ISMFD and with Ipopt
# (default bound handling and bound_relax_factor = 0), logging one CSV row
# per run and one trajectory file per run.
#
# The ISMFD algorithm and its published parameters are NOT touched: the
# solver is constructed exactly as in scripts/cutest/run_cutest.jl
# (scalar-regularized formulation), and only the requested tolerances, iteration cap and
# time limit are experiment inputs. All extra quantities are read from the
# solver's existing per-iteration history or recomputed here from (x, y).
#
# Ipopt trajectories use the capped-max_iter re-solve extraction already
# used by scripts/waternet/recorders.jl (faithful to the original authors'
# IPOPT_solver_history): Ipopt is deterministic, so the k-capped solve
# reproduces the first k steps of the full run.

using ISMFD, NLPModels, NLPModelsIpopt, ADNLPModels, LinearAlgebra, Printf

include(joinpath(@__DIR__, "metrics.jl"))

const ISMFD_MAX_ITER = 5000
const ISMFD_TIME_LIM = 300.0
const IPOPT_MAX_ITER = 300
const TRAJ_CAP       = 120     # max Ipopt re-solves per trajectory

# ---------------------------------------------------------------- sign calibration
# Both multiplier conventions are calibrated once on min (x-1)^2 s.t. x <= 0,
# whose unique KKT multiplier in L = f + y*c is y = 2. The calibration
# constant (+1 or -1) maps each solver's reported multipliers into that
# convention; the validation report records both.
function _calib_model()
    ADNLPModel(x -> (x[1] - 1.0)^2, [-0.5], [-5.0], [5.0],
               x -> [x[1]], [-Inf], [0.0])
end

function calibrate_ipopt_sign()
    nlp = _calib_model()
    st = ipopt(nlp; tol = 1e-10, print_level = 0, sb = "yes")
    y = st.multipliers[1]
    return abs(y - 2.0) < abs(-y - 2.0) ? 1.0 : -1.0
end

function calibrate_ismfd_sign()
    nlp = _calib_model()
    solver = build_ismfd(nlp, 1e-8)
    res = ISMFD.solve!(solver)
    e = res.history[end]
    y = ISMFD.nlp_constraint_multipliers(nlp, e.lambdaI_raw, e.lambdaE_raw)[1] /
        e.lambda0_raw
    return abs(y - 2.0) < abs(-y - 2.0) ? 1.0 : -1.0
end

# ---------------------------------------------------------------- ISMFD
"CUTEst-campaign configuration, scalar-regularized formulation (run_cutest.jl verbatim)."
function build_ismfd(nlp, tol)
    ISMFDSolver(
        nlp;
        verbose = false, max_iter = ISMFD_MAX_ITER,
        eps_feas = tol, eps_stat = tol,
        termination = :kkt, M_lower = 1e-1, β = 1e-3, θ = 500.0, adaptive_M = true, feas_slack = 0.0,
        time_limit_seconds = ISMFD_TIME_LIM,
        subproblem_solver = ClarabelSolver(),
        reduction_solver = ProximalGradientSolver(max_iter = 100),
        second_order = false, curvature_normalize = :fritzjohn,
    )
end

function traj_row(nlp, x, y_kkt; lambda0_bar = NaN, cons_mult = NaN,
                  bound_mult = NaN, kkt_norm = NaN)
    stat, comp = stationarity_residual(nlp, x, y_kkt)
    aj = active_jacobian_info(nlp, x)
    (obj = obj(nlp, x), feas = feas_norm(nlp, x),
     stat = stat, comp = comp,
     cons_mult_norm = cons_mult, bound_mult_norm = bound_mult,
     lambda0_bar = lambda0_bar, kkt_rescaled_norm = kkt_norm,
     act_rank = aj.rank, act_nullity = aj.nullity, sigmas = aj.sigmas,
     pl_ratio = pl_ratio(nlp, x))
end

function run_ismfd(nlp, tol, sgn)
    solver = build_ismfd(nlp, tol)
    t = @elapsed res = ISMFD.solve!(solver)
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
    (rows = rows, status = string(res.status), iters = res.iterations,
     time = t,
     lambda0_terminal = isempty(lam0s) ? NaN : lam0s[end],
     lambda0_min = isempty(lam0s) ? NaN : minimum(lam0s))
end

# ---------------------------------------------------------------- IPOPT
function ipopt_opts(tol; brf0::Bool, lm::Bool, cap::Int)
    o = Dict{Symbol,Any}(:tol => tol, :max_iter => cap,
                         :acceptable_iter => 99999,
                         :print_level => 0, :sb => "yes")
    brf0 && (o[:bound_relax_factor] = 0.0)
    lm   && (o[:hessian_approximation] = "limited-memory")
    return o
end

function ipopt_snapshot(nlp, st, sgn)
    y = sgn .* st.multipliers
    cm = norm(st.multipliers, Inf)
    bm = max(isempty(st.multipliers_L) ? 0.0 : norm(st.multipliers_L, Inf),
             isempty(st.multipliers_U) ? 0.0 : norm(st.multipliers_U, Inf))
    traj_row(nlp, st.solution, y; cons_mult = cm, bound_mult = bm)
end

function run_ipopt(nlp, tol, sgn; brf0::Bool, lm::Bool)
    local full
    t = @elapsed full = ipopt(nlp; ipopt_opts(tol; brf0, lm, cap = IPOPT_MAX_ITER)...)
    K = full.iter
    ks = K <= TRAJ_CAP ? collect(1:max(K - 1, 0)) :
         unique(round.(Int, range(1, K - 1, length = TRAJ_CAP)))
    rows = NamedTuple[]
    for k in ks
        st = try
            ipopt(nlp; ipopt_opts(tol; brf0, lm, cap = k)...)
        catch
            continue
        end
        push!(rows, merge((iter = k,), ipopt_snapshot(nlp, st, sgn)))
    end
    push!(rows, merge((iter = K,), ipopt_snapshot(nlp, full, sgn)))
    (rows = rows, status = string(full.status), iters = K, time = t,
     lambda0_terminal = NaN, lambda0_min = NaN)
end

# ---------------------------------------------------------------- writers
const TRAJ_HDR = "iter,obj,feas,stat,comp,cons_mult_norm,bound_mult_norm," *
                 "lambda0_bar,kkt_rescaled_norm,act_rank,act_nullity," *
                 "sigmas,pl_ratio\n"

fmt(v) = v isa Float64 ? @sprintf("%.10e", v) : string(v)

function write_traj(path, rows)
    open(path, "w") do io
        write(io, TRAJ_HDR)
        for r in rows
            sig = join([@sprintf("%.4e", s) for s in r.sigmas], ";")
            println(io, join([r.iter, fmt(r.obj), fmt(r.feas), fmt(r.stat),
                              fmt(r.comp), fmt(r.cons_mult_norm),
                              fmt(r.bound_mult_norm), fmt(r.lambda0_bar),
                              fmt(r.kkt_rescaled_norm), r.act_rank,
                              r.act_nullity, sig, fmt(r.pl_ratio)], ","))
        end
    end
end

const RUNS_HDR = "run_id,family,params,start_id,solver,tol,status,iters,time," *
                 "obj,feas,stat,comp,cons_mult_norm,bound_mult_norm," *
                 "lambda0_bar_terminal,lambda0_bar_min,kkt_rescaled_norm," *
                 "act_rank,act_nullity,act_sigma_min_pos,act_sigma_max," *
                 "pl_ratio\n"

function runs_csv_row(run_id, fam, start_id, solver, tol, out)
    last = out.rows[end]
    smin = isempty(last.sigmas) ? NaN : minimum(last.sigmas)
    smax = isempty(last.sigmas) ? NaN : maximum(last.sigmas)
    join([run_id, fam.name, replace(fam.params, "," => ";"), start_id, solver, fmt(tol),
          out.status, out.iters, @sprintf("%.2f", out.time),
          fmt(last.obj), fmt(last.feas), fmt(last.stat), fmt(last.comp),
          fmt(last.cons_mult_norm), fmt(last.bound_mult_norm),
          fmt(out.lambda0_terminal), fmt(out.lambda0_min),
          fmt(last.kkt_rescaled_norm), last.act_rank, last.act_nullity,
          fmt(smin), fmt(smax), fmt(last.pl_ratio)], ",")
end

"Run all three solver configurations on one (instance, start, tol) cell."
function run_cell!(io_runs, trajdir, fam, start_id, x0, tol, signs)
    nlp_of() = fam.build(copy(x0))
    lm = fam.name == "water_network" &&
         parse(Float64, split(split(fam.params, "p=")[2], ",")[1]) < 2
    cells = [
        ("ISMFD",      () -> run_ismfd(nlp_of(), tol, signs.ismfd)),
        ("IPOPT",      () -> run_ipopt(nlp_of(), tol, signs.ipopt; brf0 = false, lm)),
        ("IPOPT_brf0", () -> run_ipopt(nlp_of(), tol, signs.ipopt; brf0 = true,  lm)),
    ]
    for (label, go) in cells
        out = go()
        rid = replace(join([fam.name, fam.params, "s$start_id", label,
                            @sprintf("%.0e", tol)], "_"), "," => "-", "=" => "")
        println(io_runs, runs_csv_row(rid, fam, start_id, label, tol, out))
        write_traj(joinpath(trajdir, rid * ".csv"), out.rows)
        @printf("  %-52s %-12s iters=%-5d feas=%.1e stat=%.1e mult=%.1e\n",
                rid, out.status, out.iters, out.rows[end].feas,
                out.rows[end].stat, out.rows[end].cons_mult_norm)
    end
end
