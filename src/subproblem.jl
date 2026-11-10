using Clarabel
using SparseArrays

"""
    AbstractSubproblemSolver

Base type for subproblem solvers in Step 1 of the IS-MFD algorithm.
"""
abstract type AbstractSubproblemSolver end

"""
    solve_subproblem(solver, grad_f, cI_vals, JI, M, x, lvar, uvar;
                     JE=nothing, cE_vals=nothing, linearize_cE=false)

Solve the model subproblem

    min_d  max{ grad_f' d,
                cI_i + JI[i,:]' d - (cI_i)_+,  i=1,...,m } + (M/2)||d||^2

subject to

    lvar <= x + d <= uvar,
    JE[i,:] * d = rhs_i,   i=1,...,p

where:
- if `JE === nothing`, there are no equality constraints;
- if `linearize_cE == false`, then rhs_i = 0, i.e. JE(x) d = 0;
- if `linearize_cE == true`, then rhs_i = -cE_i(x), i.e. cE(x) + JE(x) d = 0.

Notes:
- This routine does NOT enforce the nonlinear acceptance checks (4) and (5).
- This routine does NOT include a general ψ₀(x+d)-ψ₀(x) term beyond the box bounds.
"""
function solve_subproblem end

"""
    FrankWolfeSolver

Frank-Wolfe (conditional gradient) solver for the dual problem.
This is only valid for the unconstrained / no-box / no-equality case.
This is the default solver.
"""
struct FrankWolfeSolver <: AbstractSubproblemSolver
    max_iter::Int
    tol::Float64
    
    function FrankWolfeSolver(; max_iter::Int=10000000, tol::Float64=1e-3)
        new(max_iter, tol)
    end
end

function solve_subproblem(
    solver::FrankWolfeSolver,
    grad_f::AbstractVector,
    cI_vals::AbstractVector,
    JI::AbstractMatrix,
    M::Float64,
    x::AbstractVector,
    lvar::AbstractVector,
    uvar::AbstractVector;
    JE=nothing,
    cE_vals=nothing,
    linearize_cE::Bool=false,
    psi0::AbstractPsi0=NoPsi0(),
)
    n = length(grad_f)
    m = length(cI_vals)
    if any(isfinite.(lvar)) || any(isfinite.(uvar))
        error("FrankWolfeSolver does not support variable bounds; use ClarabelSolver instead.")
    end

    if !(psi0 isa NoPsi0)
        error("FrankWolfeSolver does not support a general ψ₀ term; use ClarabelSolver instead.")
    end

    if JE !== nothing
        p = size(JE, 1)
        if p > 0
            error("FrankWolfeSolver does not support equality constraints; use ClarabelSolver instead.")
        end
    end
    
    # Dual of the subproblem, solved by Frank-Wolfe on the simplex.
    # We solve: min_x max(grad_f^T x, cI_i + JI_i^T x - (cI_i)_+, i ∈ [m]) + (M/2)||x||^2
    # 
    # Stack up c = [0; cI - cI_+] and matrix M_mat = [grad_f, JI^T]
    # where a = grad_f, b = 0, C = JI, d = cI - cI_+
    
    c = vcat([0.0], -max.(-cI_vals, 0))  # shape (m+1,)
    M_mat = hcat(grad_f, JI')      # shape (n, m+1)
    
    # Initialize dual variables at vertex 0 of the simplex
    λ = zeros(m + 1)
    λ[1] = 1.0
    
    x_opt = zeros(n)
    gap = Inf
    @info "Starting Frank-Wolfe solver for subproblem..."
    for iter in 1:solver.max_iter
        # 1. Compute primal solution: x_opt = -M_mat * λ / L
        x_opt = -(M_mat * λ) / M
        
        # 2. Gradient of dual objective f(λ) = λ^T c + (1/(2L))||M_mat λ||^2
        #    grad = c + M_mat^T * x_opt
        grad = -c .- (M_mat' * x_opt)
        
        # 3. Linear minimization: pick vertex e_i with smallest gradient entry
        i_min = argmin(grad)
        e = zeros(m + 1)
        e[i_min] = 1.0
        
        # 4. Frank-Wolfe direction and gap
        d_dir = e .- λ
        gap = -dot(grad, d_dir)  # FW gap ≥ 0
        
        # 5. Adaptive termination tolerance
        termination_tol = min(solver.tol, M / 13.0 * norm(x_opt)^2)
        
        # 6. Stopping criterion
        if gap <= termination_tol
            @info "Frank-Wolfe converged in $iter iterations with gap $gap"
            break
        end
        
        # 7. Exact line-search on [0,1]
        M_d = M_mat * d_dir
        denom = (1.0 / M) * dot(M_d, M_d)  # d_dir^T ∇² f d_dir
        gamma = min(1.0, gap / denom)

        # 8. Update
        λ .+= gamma .* d_dir
    end
    
    x_opt = -(M_mat * λ) / M
    
    return x .+ x_opt, x_opt, λ[1], λ[2:end], zeros(eltype(grad_f), 0)
end

"""
    ClarabelSolver

Clarabel-based solver for the subproblem using a conic/QP formulation.
This solver reformulates the epigraph problem as a second-order cone program (SOCP).
Supports:
- inequality model terms from cI,
- box bounds lvar <= x + d <= uvar,
- linear equality constraints JE * d = rhs.
"""
struct ClarabelSolver <: AbstractSubproblemSolver
    verbose::Bool
    max_iter::Int
    tol_gap_abs::Float64
    tol_gap_rel::Float64
    
    function ClarabelSolver(;
        verbose::Bool=false,
        max_iter::Int=200,                # raised from 100 so the tighter tol is reachable
        tol_gap_abs::Float64=1e-10,       # 1e-10 (was 1e-8): an accurate subproblem solve keeps
        tol_gap_rel::Float64=1e-10        # the per-row feasibility margin above solver noise so M
    )                                     # stays O(L) instead of blowing up near a flat optimum.
        new(verbose, max_iter, tol_gap_abs, tol_gap_rel)
    end
end

function solve_subproblem(
    solver::ClarabelSolver,
    grad_f::AbstractVector,
    cI_vals::AbstractVector,
    JI::AbstractMatrix,
    M::Float64,
    x::AbstractVector,
    lvar::AbstractVector,
    uvar::AbstractVector;
    JE=nothing,
    cE_vals=nothing,
    linearize_cE::Bool=false,
    psi0::AbstractPsi0=NoPsi0(),
    B=nothing,
)

    n = length(grad_f)
    m = length(cI_vals)

    # We solve the epigraph reformulation of the max-model + (M/2)||d||^2:
    #   min  t + (M/2)||d||^2
    #   s.t. grad_f^T d + [ψ₀(x+d) - ψ₀(x)] ≤ t            (objective row)
    #        cI_i + JI_i^T d - (cI_i)_+ ≤ t,  i ∈ [m]
    #        box on d, linearized equalities on d.
    #
    # ψ₀ is injected via psi0_clarabel(psi0, x): auxiliary variables u (e.g.
    # u_j ≥ |x_j+d_j| for ψ₀ = α||x||_1) rewrite the objective row as
    #   grad_f^T d + obj_u^T u - t ≤ obj_const (= ψ₀(x)),  plus the rows u ≥ |x+d|.
    # For NoPsi0, psi0_clarabel returns `nothing` and the program is the
    # plain [d; t] one.
    info     = psi0_clarabel(psi0, x)
    nextra   = info === nothing ? 0 : info.nextra
    obj_uvec = info === nothing ? Float64[] : info.obj_u
    obj_c    = info === nothing ? 0.0 : info.obj_const
    nz   = n + 1 + nextra          # z = [d (n); t (1); u (nextra)]
    tcol = n + 1
    ucol0 = n + 1                  # u columns are ucol0+1 : ucol0+nextra

    # Equality block
    p = 0
    eq_rhs = zeros(0)
    if JE !== nothing
        p = size(JE, 1)
        size(JE, 2) == n || error("JE must have n columns.")
        if linearize_cE
            cE_vals === nothing && error("cE_vals is required when linearize_cE=true.")
            length(cE_vals) == p || error("cE_vals length must match the number of equality rows.")
            eq_rhs = -collect(cE_vals)    # cE + JE d = 0
        else
            eq_rhs = zeros(p)            # JE d = 0
        end
    end

    # P is the quadratic regularization on the d-block only. Scalar: M·I
    # (objective (M/2)‖d‖²). With curvature (B given): the d-block becomes
    # Q = M·I + B, where B is the symmetric Lagrangian Hessian; the caller MUST
    # ensure Q - eig_floor*I is PSD so the QP stays convex. Clarabel uses the UPPER
    # triangle of P, so we pass triu(Q). B=nothing (default) => scalar M·I only.
    if B === nothing
        P = sparse(collect(1:n), collect(1:n), fill(M, n), nz, nz)
    else
        (size(B, 1) == n && size(B, 2) == n) || error("B must be n×n (got $(size(B))).")
        Qdd = Matrix{Float64}(B)                 # small n (CUTEst ≤ few hundred); densify is fine
        @inbounds for j in 1:n
            Qdd[j, j] += M                       # Q = M·I + B on the d-block
        end
        Qtri = sparse(triu(Qdd))                 # Clarabel reads the upper triangle of P
        rQ, cQ, vQ = findnz(Qtri)
        P = sparse(rQ, cQ, vQ, nz, nz)           # embed the d-block into the [d; t; u] space
    end
    q = zeros(nz)
    q[tcol] = 1.0

    num_box_rows  = count(isfinite, uvar) + count(isfinite, lvar)
    num_psi0_rows = info === nothing ? 0 : length(info.b)
    num_ineq_rows = 1 + m + num_box_rows + num_psi0_rows
    num_eq_rows   = p
    total_rows    = num_ineq_rows + num_eq_rows

    # Assemble A as a sparse matrix via COO triplets -- push only nonzeros so we
    # never materialize the total_rows×nz dense array. Dropping structural zeros
    # yields the exact same CSC (pattern and values) that sparse(A_dense) would.
    Ir = Int[]; Jc = Int[]; Vv = Float64[]
    sizehint!(Ir, (1 + m + p) * n + num_box_rows + 2 * num_psi0_rows)
    b = zeros(total_rows)
    function pushnz!(r, c, v)
        iszero(v) || (push!(Ir, r); push!(Jc, c); push!(Vv, Float64(v)))
        return nothing
    end
    row = 0

    # 1) objective row:  grad_f' d + obj_u' u - t <= obj_const
    row += 1
    @inbounds for j in 1:n
        pushnz!(row, j, grad_f[j])
    end
    pushnz!(row, tcol, -1.0)
    @inbounds for j in 1:nextra
        pushnz!(row, ucol0 + j, obj_uvec[j])
    end
    b[row] = obj_c

    # 2) JI_i' d - t <= (cI_i)_+ - cI_i
    @inbounds for i in 1:m
        row += 1
        for j in 1:n
            pushnz!(row, j, JI[i, j])
        end
        pushnz!(row, tcol, -1.0)
        b[row] = max(cI_vals[i], 0.0) - cI_vals[i]
    end

    # 3) Box on d:  d_j <= uvar_j - x_j ;  -d_j <= -(lvar_j - x_j)
    @inbounds for j in 1:n
        if isfinite(uvar[j])
            row += 1; pushnz!(row, j, 1.0);  b[row] = uvar[j] - x[j]
        end
        if isfinite(lvar[j])
            row += 1; pushnz!(row, j, -1.0); b[row] = -(lvar[j] - x[j])
        end
    end

    # 4) ψ₀ auxiliary rows over [d; u].  info.Ad/info.Au are sparse, so harvest
    #    their nonzeros in O(nnz) via findnz -- no per-row O(n) scan over 2n rows.
    if num_psi0_rows > 0
        base = row
        rA, cA, vA = findnz(info.Ad)
        @inbounds for t in eachindex(rA)
            pushnz!(base + rA[t], cA[t], vA[t])
        end
        rU, cU, vU = findnz(info.Au)
        @inbounds for t in eachindex(rU)
            pushnz!(base + rU[t], ucol0 + cU[t], vU[t])
        end
        @inbounds for k in 1:num_psi0_rows
            b[base + k] = info.b[k]
        end
        row = base + num_psi0_rows
    end

    # 5) Equality block: JE_i' d = eq_rhs_i  (ZeroCone)
    if p > 0
        @inbounds for i in 1:p
            row += 1
            for j in 1:n
                pushnz!(row, j, JE[i, j])
            end
            b[row] = eq_rhs[i]
        end
    end

    row == total_rows || error("Internal row counting error.")

    A = sparse(Ir, Jc, Vv, total_rows, nz)

    cones = Clarabel.SupportedCone[]
    push!(cones, Clarabel.NonnegativeConeT(num_ineq_rows))
    if num_eq_rows > 0
        push!(cones, Clarabel.ZeroConeT(num_eq_rows))
    end
    settings = Clarabel.Settings(
        verbose=solver.verbose,
        max_iter=solver.max_iter,
        tol_gap_abs=solver.tol_gap_abs,
        tol_gap_rel=solver.tol_gap_rel,
    )

    clarabel_solver = Clarabel.Solver()
    Clarabel.setup!(clarabel_solver, P, q, A, b, cones, settings)  # P, A already sparse
    solution = Clarabel.solve!(clarabel_solver)

    d = solution.x[1:n]

    x_new = clamp.(x .+ d, lvar, uvar)
    d_feas = x_new .- x

    # Multipliers: λ0 = obj row, λI = inequality model rows, λE = equality rows.
    # The box / ψ₀-auxiliary rows sit in between and are intentionally ignored.
    zdual = solution.z
    λ0 = length(zdual) >= 1 ? zdual[1] : 0.0

    λI = zeros(eltype(q), m)
    if m > 0 && length(zdual) >= m + 1
        λI .= zdual[2:(m+1)]
    end

    λE = zeros(eltype(q), p)
    if p > 0 && length(zdual) >= num_ineq_rows + p
        λE .= zdual[(num_ineq_rows + 1):(num_ineq_rows + p)]
    end

    return x_new, d_feas, λ0, λI, λE
end

"""
    ConvexSolver

Placeholder for future JuMP-based solver.
"""
struct ConvexSolver <: AbstractSubproblemSolver
end

function solve_subproblem(
    solver::ConvexSolver,
    grad_f::AbstractVector,
    cI_vals::AbstractVector,
    JI::AbstractMatrix,
    M::Float64,
    x::AbstractVector,
    lvar::AbstractVector,
    uvar::AbstractVector;
    JE=nothing,
    cE_vals=nothing,
    linearize_cE::Bool=false,
    psi0::AbstractPsi0=NoPsi0(),
)
    error("ConvexSolver requires JuMP which is not yet implemented. Use FrankWolfeSolver instead.")
end
