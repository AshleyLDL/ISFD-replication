# Driver: waternet dual-trajectory comparison, ISMFD + IPOPT legs.
# Writes ismfd.csv, ipopt_noperturb.csv, ipopt_perturb.csv to ~/scratch/myproject/waternet_results.
# Includes ONLY waternet.jl (recorders.jl needs OnePhase, which is not installed).

using LinearAlgebra, Printf
include(joinpath(@__DIR__, "waternet.jl"))
using ISMFD
using JuMP, Ipopt

const OUTDIR = joinpath(homedir(), "scratch", "myproject", "waternet_results")
mkpath(OUTDIR)

const H1_STAR = 0.5^1.8   # 0.2871745887492588

fullstr(v::AbstractFloat) = repr(v)   # shortest round-trip == full precision
fullstr(v) = string(v)

"Inf-norm violation of the 6 equalities + bound violation at primal point v."
function waternet_infeas(v)
    x1, x2, x3, h1, h2, h3 = v
    c = [x1 + x2 - 1.0, x1 + x3 - 0.5, x2 - 0.5,
         ploss(x1) - h1 + h2, ploss(x2) - h1 + h3, ploss(x3) - h2 + h3]
    bv = maximum(max.(0.0, -collect(v)))
    return max(maximum(abs, c), bv)
end

max_last20(y) = isempty(y) ? NaN : maximum(y[max(1, length(y) - ceil(Int, 0.2 * length(y)) + 1):end])

# ================================ ISMFD =====================================

function run_ismfd(x0, eps)
    nlp = waternet_nlp(x0 = copy(x0))
    solver = ISMFDSolver(nlp;
        verbose = false, print_iter_details = false,
        max_iter = 5000, ε = eps, termination = :kkt,
        subproblem_solver = ClarabelSolver(),
        restoration_solver = ProxLinearSolver(),
        M_lower = 1e-1, adaptive_M = true, β = 1e-3, θ = 500.0, κ = 1e-1)
    return solve!(solver)
end

# y_k over ALL general-constraint multipliers. lambdaI_bar covers inequality rows
# (empty here: all 6 constraints are equalities); lambdaE_bar covers the equality
# rows. Variable-bound multipliers are NOT exposed by ISMFD (Clarabel box rows are
# intentionally ignored in the extraction) -> noted as a deviation.
function ynorm_from_entry(it)
    it.lambda0_bar > 1e-12 || return Inf
    lam = vcat(collect(it.lambdaI_bar), collect(it.lambdaE_bar))
    isempty(lam) && return 0.0
    return maximum(abs, lam ./ it.lambda0_bar)
end

ismfd_runs = [
    ("ISMFD",            fill(1e-2, 6)),
    ("ISMFD_x0zero",     zeros(6)),
    ("ISMFD_x0interior", [0.5, 0.5, 0.25, 0.3, 0.1, 0.1]),
]

open(joinpath(OUTDIR, "ismfd.csv"), "w") do io
    println(io, "solver,iter,y_norm,lambda0,infeas,eps")
    for (name, x0) in ismfd_runs
        eps_used = 1e-6
        res = try
            run_ismfd(x0, eps_used)
        catch e
            println("== $name CRASHED at eps=1e-6: $(sprint(showerror, e))")
            nothing
        end
        if res === nothing || res.success != true
            st = res === nothing ? "CRASH" : res.status
            println("== $name eps=1e-6 not converged (status=$st); retrying eps=1e-3")
            eps_used = 1e-3
            res = run_ismfd(x0, eps_used)
        end
        ys = Float64[]
        for it in res.history
            y = ynorm_from_entry(it)
            push!(ys, y)
            println(io, join([name, string(it.iter), fullstr(y),
                              fullstr(it.lambda0_bar), fullstr(it.infeas_trial),
                              fullstr(eps_used)], ","))
        end
        @printf("== %s status=%s iters=%d eps=%g h1=%.16g infeas=%.3e max_y_last20=%.6g\n",
                name, res.status, res.iterations, eps_used, res.x[4],
                waternet_infeas(res.x), max_last20(ys))
        println("   x = ", res.x)
    end
end

# ================================ IPOPT =====================================

"Drill through JuMP backend layers to the Ipopt.Optimizer."
function find_ipopt_optimizer(o)
    o isa Ipopt.Optimizer && return o
    for f in (:model, :optimizer)
        if hasproperty(o, f)
            r = find_ipopt_optimizer(getproperty(o, f))
            r !== nothing && return r
        end
    end
    return nothing
end

function capped_ipopt_row(perturb::Bool, k::Int)
    m = waternet_jump()
    set_optimizer(m, Ipopt.Optimizer)
    set_silent(m)
    set_optimizer_attribute(m, "max_iter", k)
    set_optimizer_attribute(m, "tol", 1e-6)
    set_optimizer_attribute(m, "acceptable_iter", 99999)
    perturb || set_optimizer_attribute(m, "bound_relax_factor", 0.0)
    err = ""
    try
        optimize!(m)
    catch e
        err = string(typeof(e))
    end
    opt = try
        find_ipopt_optimizer(unsafe_backend(m))
    catch
        find_ipopt_optimizer(JuMP.backend(m))
    end
    inner = opt === nothing ? nothing : opt.inner
    ts = try string(termination_status(m)) catch; "unknown" end
    if err != ""
        ts *= ";" * err
    end
    if inner === nothing
        return (k = k, y = NaN, mg = NaN, mL = NaN, mU = NaN,
                h1 = NaN, infeas = NaN, status = "no_inner:" * ts)
    end
    mg = isempty(inner.mult_g)   ? 0.0 : norm(inner.mult_g, Inf)
    mL = isempty(inner.mult_x_L) ? 0.0 : norm(inner.mult_x_L, Inf)
    mU = isempty(inner.mult_x_U) ? 0.0 : norm(inner.mult_x_U, Inf)
    return (k = k, y = max(mg, mL, mU), mg = mg, mL = mL, mU = mU,
            h1 = inner.x[4], infeas = waternet_infeas(inner.x), status = ts)
end

function final_ipopt(perturb::Bool)
    m = waternet_jump()
    set_optimizer(m, Ipopt.Optimizer)
    set_silent(m)
    set_optimizer_attribute(m, "max_iter", 300)
    set_optimizer_attribute(m, "tol", 1e-6)
    set_optimizer_attribute(m, "acceptable_iter", 99999)
    perturb || set_optimizer_attribute(m, "bound_relax_factor", 0.0)
    err = ""
    try
        optimize!(m)
    catch e
        err = string(typeof(e))
    end
    ts = try string(termination_status(m)) catch; "unknown" end
    its = try JuMP.MOI.get(m, JuMP.MOI.BarrierIterations()) catch; -1 end
    h1 = try value(m[:h][1]) catch; NaN end
    xv = try value.(m[:x]) catch; fill(NaN, 3) end
    hv = try value.(m[:h]) catch; fill(NaN, 3) end
    @printf("== IPOPT %s UNCAPPED: status=%s%s iters=%d h1=%.16g\n",
            perturb ? "w. perturb" : "w/o perturb", ts, err == "" ? "" : ";" * err, its, h1)
    println("   x = ", xv, "  h = ", hv)
end

for (perturb, fname, sname) in [(false, "ipopt_noperturb.csv", "Ipopt w/o perturb"),
                                (true,  "ipopt_perturb.csv",   "Ipopt w. perturb")]
    rows = [capped_ipopt_row(perturb, k) for k in 0:60]
    open(joinpath(OUTDIR, fname), "w") do io
        println(io, "solver,iter,y_norm,mult_g,mult_xL,mult_xU,h1,infeas,status")
        for r in rows
            println(io, join([sname, string(r.k), fullstr(r.y), fullstr(r.mg),
                              fullstr(r.mL), fullstr(r.mU), fullstr(r.h1),
                              fullstr(r.infeas), r.status], ","))
        end
    end
    ys = [r.y for r in rows if !isnan(r.y)]
    last = rows[end]
    @printf("== %s sweep: max_y=%.6g max_y_last20=%.6g last_row(k=%d): y=%.6g h1=%.16g infeas=%.3e status=%s\n",
            sname, isempty(ys) ? NaN : maximum(ys), max_last20([r.y for r in rows]),
            last.k, last.y, last.h1, last.infeas, last.status)
    final_ipopt(perturb)
end

println("DONE. h1* = ", H1_STAR)
