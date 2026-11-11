# Shared code for the ISFD-vs-LCPG comparison on the QCQP instances of Section 8.1 of [Boob2025].
using ISFD, NLPModels
using LinearAlgebra
using Arpack, SparseArrays
using JuMP
import Clarabel

# -------------------------------------------------------------- analytic NLP
mutable struct QCQPModel{T} <: AbstractNLPModel{T, Vector{T}}
    meta::NLPModelMeta{T, Vector{T}}
    counters::Counters
    Q::Vector{SparseMatrixCSC{T,Int}}
    b::Vector{Vector{T}}
    cc::Vector{T}                          # length m+1, cc[i+1] is the constant of constraint i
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
# Objective without the constant c[1] = -10 of the instance files, as the paper writes it.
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
# L_i = ||Q_i||_2 for LCPG's step sizes, estimated with ARPACK as in the reference
# implementation of [Boob2025]. If ARPACK does not converge, a dense eigendecomposition is used.
function _lmax(Q)
    try
        vals, _ = Arpack.eigs(Q; nev = 1, which = :LM, tol = 1e-3)
        return abs(vals[1])
    catch e
        @warn "ARPACK did not converge for a Q_i, falling back to a dense eigendecomposition." exception=e
        S = Symmetric(Matrix(Q))
        return max(abs(eigmax(S)), abs(eigmin(S)))
    end
end

# LCPG of [Boob2025], a Julia translation of their Python reference implementation.
# Built-in stopping rule: the shared residual is at most ε and ||c^+(x)||_2 at most
# eps_feas, or the iterates stagnate (relative step at most 1e-9), else max_iter.
# A function `stop_callback` overrides this rule. It is called after every iteration
# (fields in "Trying another stopping rule" in scripts/qcqp/README.md) and the run
# stops when it returns `true`. Its `native_stop` field is the built-in rule above.
function lcpg_clarabel(Q, b, c, α; max_iter=1000, ε=1e-4, eps_feas=1e-5, stop_callback=nothing)
    m = length(Q) - 1; d = length(b[1])
    L = [_lmax(Q[i]) for i in 1:m+1]
    x = zeros(d); y = zeros(m)
    s = zeros(m + 1)
    eval_c(i, z) = 0.5 * dot(z, Q[i] * z) + dot(b[i], z) + c[i]
    grad_c(i, z) = Q[i] * z + b[i]
    eta0 = 0.001 .* [eval_c(i+1, x) for i in 1:m]
    etak = copy(eta0); eta_tgt = zeros(m)
    stop = "max_iter"; kfin = max_iter
    psi_old = Inf                          # previous ψ, Inf at the start so the first boob_resi is Inf
    for k in 0:max_iter-1
        xbar = Vector{Vector{Float64}}(undef, m + 1)
        for i in 1:m+1
            g = grad_c(i, x); o = eval_c(i, x)
            xbar[i] = x .- g ./ L[i]
            s[i] = o - dot(g, g) / (2L[i])
        end
        mdl = Model(Clarabel.Optimizer); set_silent(mdl)
        set_optimizer_attribute(mdl, "tol_gap_abs", 1e-10)   # the same Clarabel tolerance as ISFD's subproblems
        set_optimizer_attribute(mdl, "tol_gap_rel", 1e-10)
        @variable(mdl, xv[1:d]); @variable(mdl, t[1:d] >= 0)
        @constraint(mdl, t .>= xv); @constraint(mdl, t .>= -xv)
        @objective(mdl, Min, (L[1]/2)*sum((xv[j]-xbar[1][j])^2 for j in 1:d) + α*sum(t))
        cons = Vector{ConstraintRef}(undef, m)
        for i in 1:m
            cons[i] = @constraint(mdl, (L[i+1]/2)*sum((xv[j]-xbar[i+1][j])^2 for j in 1:d) <= etak[i] - s[i+1])
        end
        optimize!(mdl)
        xnew = value.(xv); ynew = [abs(dual(cons[i])) for i in 1:m]
        res = shared_residual(Q, b, c, α, xnew, ynew)
        rel = norm(x - xnew) / max(1.0, norm(x))          # rel uses OLD x (x not yet overwritten)
        psi = 0.5*dot(xnew, Q[1]*xnew) + dot(b[1], xnew) + c[1] + α*sum(abs, x)  # f0(xnew) + α‖x_old‖₁, the lagged ℓ₁ term of the reference implementation
        resi_nat = max(rel, abs(psi - psi_old))           # the reference implementation stops when max(rel, |Δψ|) <= 1e-4
        x = xnew; y = ynew
        etak .+= (eta_tgt .- eta0) ./ ((k+1)*(k+2))
        psi_old = psi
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
    return (x=x, λ=y, iters=kfin, stop=stop)
end

# ---------------------------------------------- run both methods on one instance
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
        lcpg_clarabel(Qw, bw, cw, 1.0; max_iter=3, ε=1e-4)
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

# Run LCPG and then ISFD on one instance and grade both returned points with
# shared_residual. A function `stop_callback` overrides the stopping rule of both
# methods, see "Trying another stopping rule" in scripts/qcqp/README.md.
function run_cell(Q, b, c, α; ε=1e-4, eps_feas=1e-5, isfd_maxit=1000, lcpg_maxit=1000,
                  stop_callback=nothing)
    m = length(Q) - 1; n = length(b[1]); x0 = zeros(n)
    _warmup!()

    t = @elapsed lc = lcpg_clarabel(Q, b, c, α; max_iter=lcpg_maxit, ε=ε, eps_feas=eps_feas,
                                    stop_callback=stop_callback)
    lk = shared_residual(Q, b, c, α, lc.x, lc.λ)
    lcpg = (obj=qcqp_obj(Q,b,c,lc.x,α), kkt=lk.kkt, feas=lk.feas, iters=lc.iters, stop=lc.stop, time=t)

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
                          M_lower=1e-1, β=1e-3, θ=500.0, feas_slack=1e-7,   # see the feasibility part of scripts/qcqp/README.md
                          verbose=false, print_iter_details=false, stop_callback=isfd_callback)
        res = solve!(sol)
    end
    hL = res.history[end]
    λ_is = hL.lambda0_bar > 1e-12 ? (hL.lambdaI_bar ./ hL.lambda0_bar) : fill(Inf, m)
    ik = shared_residual(Q, b, c, α, res.x, λ_is)
    isfd = (obj=qcqp_obj(Q,b,c,res.x,α), kkt=ik.kkt, feas=ik.feas,
             iters=res.iterations, status=res.status, time=t2)

    return (lcpg=lcpg, isfd=isfd)
end
