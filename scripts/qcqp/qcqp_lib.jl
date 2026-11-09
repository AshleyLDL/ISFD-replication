# Shared library for the ISFD-vs-LCPG QCQP comparison ([Boob2025], problem 8.1).
using ISFD, NLPModels
using LinearAlgebra
using Arpack, SparseArrays, Random, Printf
using JuMP
import Clarabel

# ----------------------------------------------------------------- instances
# Convex instances: Q_i = A' * diag(d) * A with A sparse (density 0.01) and
# the entries of d uniform in the range `eig`. Linear terms b = randn .+ 10,
# constants c = -10, plus the ball constraint. Layout: Q[1] = objective,
# Q[2..K+1] = quadratic constraints, Q[K+2] = ball. All matrices kept sparse.
function gen_cvx_qcqp(n::Int, n_quad_con::Int; eig=(0.001, 100.0), rng)
    K = n_quad_con + 1
    Q = Vector{SparseMatrixCSC{Float64,Int}}(undef, K + 1)
    b = Vector{Vector{Float64}}(undef, K + 1)
    c = zeros(K + 1)
    for i in 1:K
        A  = sprand(rng, n, n, 0.01)
        dd = eig[1] .+ (eig[2] - eig[1]) .* rand(rng, n)
        Q[i] = A' * Diagonal(dd) * A
        b[i] = randn(rng, n) .+ 10.0
        c[i] = -10.0
    end
    Q[K + 1] = sparse(1.0I, n, n)         # ball 1/2||x||^2 - 10 <= 0
    b[K + 1] = zeros(n); c[K + 1] = -10.0
    return Q, b, c
end

# Nonconvex instances ([Boob2025], Table 4): Q_i = P_i - 10 I with P_i by
# the convex construction. The ball is not shifted.
function gen_ncvx_qcqp(n::Int, n_quad_con::Int; eig=(1.0, 1000.0), shift=10.0, rng)
    Q, b, c = gen_cvx_qcqp(n, n_quad_con; eig=eig, rng=rng)
    for i in 1:(n_quad_con + 1)           # shift objective + quad constraints, NOT the ball
        Q[i] = Q[i] - shift * sparse(1.0I, n, n)
    end
    return Q, b, c
end

# -------------------------------------------------------------- analytic NLP
mutable struct QCQPModel{T} <: AbstractNLPModel{T, Vector{T}}
    meta::NLPModelMeta{T, Vector{T}}
    counters::Counters
    Q::Vector{SparseMatrixCSC{T,Int}}
    b::Vector{Vector{T}}
    cc::Vector{T}                          # length m+1; cc[i+1] = constant of constraint i
end
function QCQPModel(Q, b, cc::Vector{Float64}, x0::Vector{Float64})
    n = length(x0); m = length(Q) - 1
    meta = NLPModelMeta(n; ncon=m, x0=x0,
        lcon=fill(-Inf, m), ucon=zeros(m),
        lvar=fill(-Inf, n), uvar=fill(Inf, n),
        nnzj=m * n, nnzh=0, name="QCQP")
    return QCQPModel{Float64}(meta, Counters(), Q, b, cc)
end
NLPModels.obj(nlp::QCQPModel, x::AbstractVector) = 0.5 * dot(x, nlp.Q[1] * x) + dot(nlp.b[1], x)
function NLPModels.grad!(nlp::QCQPModel, x::AbstractVector, g::AbstractVector)
    g .= nlp.Q[1] * x .+ nlp.b[1]; return g
end
function NLPModels.cons!(nlp::QCQPModel, x::AbstractVector, cx::AbstractVector)
    @inbounds for i in 1:nlp.meta.ncon
        cx[i] = 0.5 * dot(x, nlp.Q[i+1] * x) + dot(nlp.b[i+1], x) + nlp.cc[i+1]
    end
    return cx
end
function NLPModels.jac(nlp::QCQPModel, x::AbstractVector)
    m, n = nlp.meta.ncon, nlp.meta.nvar
    J = Matrix{eltype(x)}(undef, m, n)
    @inbounds for i in 1:m
        J[i, :] .= nlp.Q[i+1] * x .+ nlp.b[i+1]
    end
    return J
end

# -------------------------------------------------------- shared KKT residual
# qcqp_obj omits the objective constant c[1], which the generator of
# [Boob2025] sets to -10, so the reported value matches the objective as the
# paper writes it. The constant shifts every objective by the same amount and
# changes no iterate. Add c[1] to compare with the numbers printed in the
# Table 3 of [Boob2025], which include it.
qcqp_obj(Q, b, c, x, α) = 0.5 * dot(x, Q[1] * x) + dot(b[1], x) + α * sum(abs, x)
function shared_residual(Q, b, c, α, x, λ)
    m = length(Q) - 1
    w = Q[1] * x + b[1]
    for i in 1:m
        w .+= λ[i] .* (Q[i+1] * x + b[i+1])
    end
    y  = sign.(x .- w) .* max.(abs.(x .- w) .- α, 0.0)
    R1 = norm(x .- y)
    cv = [0.5 * dot(x, Q[i+1] * x) + dot(b[i+1], x) + c[i+1] for i in 1:m]
    comp = sum(abs.(λ .* cv))
    feas = norm(max.(cv, 0.0))
    return (R1=R1, comp=comp, kkt=max(R1, comp), feas=feas)
end

# --------------------------------------------------------------- LCPG (Clarabel)
# L_i for the LCPG stepsize rule. Faithful port of the [Boob2025] reference
# implementation (qp_utils.eig_lead): the leading eigenvalue in MAGNITUDE via
# ARPACK with tol = 1e-3, absolute value taken. scipy.sparse.linalg.eigs and
# Arpack.jl call the same ARPACK library with the same parameters, so this is
# their L_i, not a re-derived one. `ISFD_LMAX=exact` switches to a dense
# eigendecomposition (used only for the a-posteriori check that L_i >= ||Q_i||_2).
function _lmax(Q)
    if get(ENV, "ISFD_LMAX", "arpack") == "exact"
        S = Symmetric(Matrix(Q))
        return max(abs(eigmax(S)), abs(eigmin(S)))
    end
    try
        vals, _ = Arpack.eigs(Q; nev = 1, which = :LM, tol = 1e-3)
        return abs(vals[1])
    catch e                       # mirrors their ArpackNoConvergence fallback
        @warn "ARPACK did not converge for a Q_i; falling back to a dense eigendecomposition." exception=e
        S = Symmetric(Matrix(Q))
        return max(abs(eigmax(S)), abs(eigmin(S)))
    end
end
# Termination (the shared stopping criterion): stop when KKT <= ε and
# feas <= eps_feas, else run to max_iter (or stagnation, rel <= 1e-9). Also record
# where the native relative-change stop of [Boob2025] would have fired
# (iters_rel), for context.
#
# `stop_callback`: nothing (default) keeps the stopping rule above. A function
# replaces it: it is called after every iteration with the NamedTuple described
# at `run_cell` (method = "LCPG", plus `boob_resi`, the quantity of the native
# rule of [Boob2025]), and the run stops when it returns `true`.
function lcpg_clarabel(Q, b, c, α; max_iter=1000, ε=1e-4, eps_feas=1e-5, rel_tol=ε, traj_every=0,
                       subtol=1e-10,    # Clarabel tol_gap_abs/rel, ISFD's setting. `nothing` = Clarabel's default (~1e-8)
                       stop_callback=nothing)
    m = length(Q) - 1; d = length(b[1])
    L = [abs(_lmax(Q[i])) for i in 1:m+1]
    x = zeros(d); y = zeros(m)
    s = zeros(m + 1)
    eval_c(i, z) = 0.5 * dot(z, Q[i] * z) + dot(b[i], z) + c[i]
    grad_c(i, z) = Q[i] * z + b[i]
    eta0 = 0.001 .* [eval_c(i+1, x) for i in 1:m]
    etak = copy(eta0); eta_tgt = zeros(m)
    ngrad = 0; stop = "max_iter"; kfin = max_iter; iters_rel = -1
    tbuild = 0.0; tsolve = 0.0             # JuMP model construction vs Clarabel optimize! wall-clock
    traj = Tuple{Int,Float64}[]            # (iter, KKT) when traj_every>0
    nat_obj = NaN; nat_kkt = NaN          # snapshot at LCPG's native (Boob) relative-change stop
    psi_old = Inf                          # lagged objective for |Δψ|. Inf means iteration 0 never fires the stop
    for k in 0:max_iter-1
        xbar = Vector{Vector{Float64}}(undef, m + 1)
        for i in 1:m+1
            g = grad_c(i, x); o = eval_c(i, x)
            xbar[i] = x .- g ./ L[i]
            s[i] = o - dot(g, g) / (2L[i])
        end
        ngrad += 1
        tbuild += @elapsed begin
            mdl = Model(Clarabel.Optimizer); set_silent(mdl)
            if subtol !== nothing
                set_optimizer_attribute(mdl, "tol_gap_abs", subtol)
                set_optimizer_attribute(mdl, "tol_gap_rel", subtol)
            end
            @variable(mdl, xv[1:d]); @variable(mdl, t[1:d] >= 0)
            @constraint(mdl, t .>= xv); @constraint(mdl, t .>= -xv)
            @objective(mdl, Min, (L[1]/2)*sum((xv[j]-xbar[1][j])^2 for j in 1:d) + α*sum(t))
            cons = Vector{ConstraintRef}(undef, m)
            for i in 1:m
                cons[i] = @constraint(mdl, (L[i+1]/2)*sum((xv[j]-xbar[i+1][j])^2 for j in 1:d) <= etak[i] - s[i+1])
            end
        end
        tsolve += @elapsed optimize!(mdl)
        xnew = value.(xv); ynew = [abs(dual(cons[i])) for i in 1:m]
        res = shared_residual(Q, b, c, α, xnew, ynew)
        rel = norm(x - xnew) / max(1.0, norm(x))          # rel uses OLD x (x not yet overwritten)
        psi = 0.5*dot(xnew, Q[1]*xnew) + dot(b[1], xnew) + c[1] + α*sum(abs, x)  # f0(xnew) + α‖x_old‖₁, the lagged ℓ₁ term of the reference implementation
        resi_nat = max(rel, abs(psi - psi_old))           # native rule of [Boob2025]: max(rel, |Δψ|)
        x = xnew; y = ynew
        etak .+= (eta_tgt .- eta0) ./ ((k+1)*(k+2))
        if iters_rel < 0 && resi_nat <= rel_tol            # native stop of [Boob2025], recorded as a snapshot only
            iters_rel = k + 1; nat_obj = qcqp_obj(Q, b, c, xnew, α); nat_kkt = res.kkt
        end
        psi_old = psi
        (traj_every > 0 && (k % traj_every == 0)) && push!(traj, (k + 1, res.kkt))
        if stop_callback === nothing
            if res.kkt <= ε && res.feas <= eps_feas
                stop = "kkt"; kfin = k + 1; break
            elseif rel <= 1e-9
                stop = "stagnated"; kfin = k + 1; break
            end
        elseif stop_callback((method = "LCPG", iter = k + 1, x = xnew, lambda = ynew,
                              kkt = res.kkt, R1 = res.R1, comp = res.comp, feas = res.feas,
                              obj = qcqp_obj(Q, b, c, xnew, α),
                              native_stop = (res.kkt <= ε && res.feas <= eps_feas) || rel <= 1e-9,
                              boob_resi = resi_nat)) === true
            stop = "callback"; kfin = k + 1; break
        end
    end
    return (x=x, λ=y, ngrad=ngrad, iters=kfin, stop=stop, iters_rel=iters_rel,
            nat_obj=nat_obj, nat_kkt=nat_kkt, traj=traj, tbuild=tbuild, tsolve=tsolve)
end

# Best-fit KKT residual at a point x: minimize, over λ >= 0 (with λ_i = 0
# on inactive constraints) and u in ∂||x||₁, the stationarity norm
# ||∇f + Σ λ_i ∇c_i + α u||₂. A value near 0 means x IS a KKT point for SOME
# valid multipliers, so a large self-reported residual just means loose duals.
function best_fit_kkt(Q, b, c, α, x; act_tol=1e-4)
    n = length(x); m = length(Q) - 1
    g = Q[1] * x + b[1]
    Jr = [Q[i+1] * x + b[i+1] for i in 1:m]
    cv = [0.5 * dot(x, Q[i+1] * x) + dot(b[i+1], x) + c[i+1] for i in 1:m]
    mdl = Model(Clarabel.Optimizer); set_silent(mdl)
    set_optimizer_attribute(mdl, "tol_gap_abs", 1e-10)
    set_optimizer_attribute(mdl, "tol_gap_rel", 1e-10)
    @variable(mdl, λ[1:m] >= 0)
    for i in 1:m
        abs(cv[i]) < act_tol || @constraint(mdl, λ[i] == 0)        # complementarity
    end
    @variable(mdl, u[1:n])
    for j in 1:n
        abs(x[j]) > 1e-8 ? @constraint(mdl, u[j] == sign(x[j])) : @constraint(mdl, -1 <= u[j] <= 1)
    end
    s = [g[j] + sum(λ[i] * Jr[i][j] for i in 1:m) + α * u[j] for j in 1:n]
    @variable(mdl, t >= 0)
    @constraint(mdl, [t; s] in SecondOrderCone())
    @objective(mdl, Min, t)
    optimize!(mdl)
    return objective_value(mdl)
end

# ---------------------------------------------- run both methods on one instance
# `lcpg_subtol` is the Clarabel tolerance of LCPG's level subproblems. It
# defaults to 1e-10, the value ISFD uses for its own model subproblems, so the
# two methods are compared under IDENTICAL subproblem accuracy. Pass `nothing`
# to fall back to Clarabel's default (~1e-8) for a sensitivity check.

# Compile both solvers on a throwaway 5-dimensional instance so that neither
# method's reported time contains first-call compilation. Runs once per process.
const _WARMED = Ref(false)
function _warmup!()
    _WARMED[] && return nothing
    _WARMED[] = true
    d = 5
    Qw = [sparse(1.0I, d, d), sparse(1.0I, d, d)]
    bw = [fill(0.1, d), fill(-0.1, d)]
    cw = [0.0, -1.0]
    try
        lcpg_clarabel(Qw, bw, cw, 1.0; max_iter=3, ε=1e-4, subtol=1e-10)
    catch
    end
    try
        sw = ISFDSolver(QCQPModel(Qw, bw, cw, zeros(d)); psi0=L1Psi0(1.0),
                         max_iter=3, eps_stat=1e-4, eps_feas=1e-5, termination=:kkt,
                         subproblem_solver=ClarabelSolver(),
                         reduction_solver=ProximalGradientSolver(),
                         M_lower=1e-1, β=1e-3, θ=500.0, feas_slack=1e-7,
                         verbose=false, print_iter_details=false)
        solve!(sw)
    catch
    end
    return nothing
end

# `stop_callback`: nothing (default) runs both methods with the stopping rule of
# the paper. A function `f` replaces that rule for BOTH methods. After every
# iteration each method calls f(st) with the same NamedTuple:
#   method       "ISFD" or "LCPG"
#   iter         iteration count
#   x            current point
#   lambda       inequality multipliers (ISFD: bar lambda_I / bar lambda_0)
#   kkt, R1, comp, feas   shared_residual(Q, b, c, alpha, x, lambda): the
#                residual r_fp, its stationarity and complementarity parts, and
#                ||c^+(x)||_2, the quantities the paper's rule uses
#   obj          objective value, without the constant (qcqp_obj)
#   native_stop  whether the paper's rule would stop here
# LCPG also passes `boob_resi`, the quantity of its native rule in [Boob2025].
# The method stops when f returns `true`. See scripts/qcqp/README.md.
function run_cell(Q, b, c, α; ε=1e-4, eps_feas=1e-5, isfd_maxit=1000, lcpg_maxit=1000,
                  lcpg_subtol=1e-10, stop_callback=nothing)
    m = length(Q) - 1; n = length(b[1]); x0 = zeros(n)

    # Warm-up: Julia compiles a method on its first call, and whichever solver
    # runs first would otherwise absorb ~15 s of compilation into its timing.
    # Solve a tiny instance with BOTH solvers first so the reported wall-clock
    # times are steady-state and comparable.
    _warmup!()

    t = @elapsed lc = lcpg_clarabel(Q, b, c, α; max_iter=lcpg_maxit, ε=ε, eps_feas=eps_feas,
                                    subtol=lcpg_subtol, stop_callback=stop_callback)
    lk = shared_residual(Q, b, c, α, lc.x, lc.λ)
    lcpg = (obj=qcqp_obj(Q,b,c,lc.x,α), kkt=lk.kkt, R1=lk.R1, comp=lk.comp, feas=lk.feas,
            iters=lc.iters, grad=lc.ngrad, stop=lc.stop, iters_rel=lc.iters_rel, time=t,
            nat_obj=lc.nat_obj, nat_kkt=lc.nat_kkt)   # snapshot at LCPG's native relative-change stop

    # ISFD reports Fritz-John multipliers. Convert them to the shared form
    # before calling the reader's rule, so both methods are judged alike.
    isfd_callback = stop_callback === nothing ? nothing : function (st)
        if st.lambda0_bar > 1e-12
            λ̂ = st.lambdaI_bar ./ st.lambda0_bar
            r = shared_residual(Q, b, c, α, st.x, λ̂)
            kkt, R1, comp, feas = r.kkt, r.R1, r.comp, r.feas
        else
            λ̂ = fill(Inf, m); kkt = R1 = comp = Inf; feas = st.feas
        end
        return stop_callback((method = "ISFD", iter = st.iter, x = st.x, lambda = λ̂,
                              kkt = kkt, R1 = R1, comp = comp, feas = feas,
                              obj = qcqp_obj(Q, b, c, st.x, α), native_stop = st.native_stop))
    end

    nlp = QCQPModel(Q, b, c, x0)
    t2 = @elapsed begin
        sol = ISFDSolver(nlp; psi0=L1Psi0(α), max_iter=isfd_maxit, eps_stat=ε, eps_feas=eps_feas, termination=:kkt,
                          subproblem_solver=ClarabelSolver(), reduction_solver=ProximalGradientSolver(),
                          M_lower=1e-1, β=1e-3, θ=500.0, feas_slack=1e-7,   # numerical tolerance for the unscaled quadratic constraints; see the feasibility section of scripts/qcqp/README.md
                          verbose=false, print_iter_details=false, stop_callback=isfd_callback)
        res = solve!(sol)
    end
    hL = res.history[end]
    λ_is = hL.lambda0_bar > 1e-12 ? (hL.lambdaI_bar ./ hL.lambda0_bar) : fill(Inf, m)
    ik = shared_residual(Q, b, c, α, res.x, λ_is)
    isfd = (obj=qcqp_obj(Q,b,c,res.x,α), kkt=ik.kkt, R1=ik.R1, comp=ik.comp, feas=ik.feas,
             fj=hL.r_fj, iters=res.iterations, grad=res.iterations, status=res.status, time=t2)

    return (lcpg=lcpg, isfd=isfd)
end
