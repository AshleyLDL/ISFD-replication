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
    reselect::Bool=false,
)
    n = length(grad_f)
    m = length(cI_vals)
    if reselect
        error("FrankWolfeSolver does not support multiplier reselection; use ClarabelSolver instead.")
    end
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
    
    # Construct the dual problem following Python implementation:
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
    
    @info "gap = $(gap)"
    # Final primal solution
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
    reselect::Bool=false,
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
    # For NoPsi0, psi0_clarabel returns `nothing` and this reduces to the
    # previous [d; t] program exactly.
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

    # P is the quadratic regularization on the d-block only. First-order: M·I
    # (so the objective is (M/2)‖d‖²). Second-order (B given): the d-block becomes
    # Q = M·I + B, where B is the symmetric Lagrangian Hessian; the caller MUST
    # ensure Q - eig_floor*I is PSD so the QP stays convex. Clarabel uses the UPPER
    # triangle of P, so we pass triu(Q). B=nothing (default) => exact old behavior.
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

    if !reselect
        return x_new, d_feas, λ0, λI, λE
    end

    # REPORTING-ONLY dual reselection: re-pick the certificate on the dual
    # optimal face of the QP just solved (max λ0, then min ‖λE‖) instead of
    # whatever interior point Clarabel happened to return. The primal step and
    # the original duals above are untouched; on any failure the caller keeps
    # the original duals (reselection must never break a run).
    resel = reselect_max_lambda0(
        P, q, A, b, solution.x, zdual, m, p, num_ineq_rows,
        max(solver.tol_gap_abs, solver.tol_gap_rel),
    )
    if !resel.ok
        RESELECT_FALLBACK_COUNT[] += 1
        @warn "Multiplier reselection fell back to the original duals ($(resel.reason))." maxlog=3
        resel = (ok = false, λ0 = λ0, λI = copy(λI), λE = copy(λE), reason = resel.reason)
    end

    return x_new, d_feas, λ0, λI, λE, resel
end

# --- Reporting-only dual reselection (max-λ0 certificate) -----------------------

"Count of reselection fallbacks (diagnostic only; a fallback is never fatal)."
const RESELECT_FALLBACK_COUNT = Ref(0)

"""
    reselect_max_lambda0(P, q, A, b, zstar, ydual, m, p, num_ineq_rows, tol_gap)

REPORTING-ONLY reselection of the Step-1 dual certificate. Given the solved
subproblem in Clarabel form (min ½z'Pz + q'z s.t. Az + s = b, s in
Nonnegative(num_ineq_rows) × Zero(p)) with primal optimum `zstar` and dual
optimum `ydual`, the dual optimal face is characterized against `zstar` as

    D = { y : A'y = -(Sym(P) zstar + q),           (stationarity, incl. the
                                                    t-row  λ0 + ΣλI = 1)
          y_i >= 0 on inequality rows,             (cone signs; λE rows free)
          y_i  = 0 on inequality rows whose slack b_i - (A zstar)_i exceeds
                 the active tolerance }            (complementarity)

and the reported certificate is re-picked to maximize the normalized
Fritz-John weight λ0_bar = λ0 / (1 + ‖λE‖₁) (paper eq. (6)), in two stages:

  Stage 1 (LP): maximize λ0 (the objective-row dual) over D.
  Stage 2 (QP): minimize ‖λE‖₂² over D ∩ { λ0 >= λ0_max - 1e-9 }
  (a smooth face-selection heuristic; the REPORTED normalization uses ‖λE‖₁).

Both stages are solved with Clarabel over the KEPT duals only (active
inequality rows + all equality rows); the stationarity equalities are relaxed
row-wise just enough that the original duals are feasible, so a face
misidentification cannot manufacture an infeasible stage. If the objective row
is inactive, λ0 = 0 is forced (an honest FJ certificate -- never clamped up).

Returns `(ok, λ0, λI, λE, reason)`. On ANY failure (solver error, bad status)
`ok = false` and the caller must keep the original duals. The result is never
used in an algorithmic decision -- trajectory is identical with or without it.
"""
function reselect_max_lambda0(P, q, A, b, zstar, ydual, m, p, num_ineq_rows, tol_gap)
    fail(reason) = (ok = false, λ0 = 0.0, λI = zeros(m), λE = zeros(p), reason = reason)
    try
        total_rows, nz = size(A)
        (length(ydual) == total_rows && length(zstar) == nz) || return fail("dimension_mismatch")

        # Stationarity RHS: A'y = -(Sym(P) zstar + q). P carries only the upper
        # triangle (Clarabel convention), so symmetrize for the matvec.
        rhs = -(Symmetric(P, :U) * zstar .+ q)

        # Complementarity via active sets: keep an inequality-row dual iff the
        # row is active at zstar (slack <= tol, scaled per row); equality-row
        # duals (λE) are always kept. Dropped duals are fixed to zero.
        slack = b .- A * zstar
        act_base = max(1e-8, 10 * tol_gap)
        keep = Int[]
        for i in 1:num_ineq_rows
            slack[i] <= act_base * (1 + abs(b[i])) && push!(keep, i)
        end
        n_ineq_keep = length(keep)
        append!(keep, (num_ineq_rows + 1):total_rows)
        K = length(keep)
        K == 0 && return fail("empty_face")
        # Position of λ0 among the kept duals; 0 => objective row inactive, so
        # complementarity forces λ0 = 0 on the whole face (FJ-honest).
        obj_pos = (n_ineq_keep >= 1 && keep[1] == 1) ? 1 : 0

        G = copy(transpose(A[keep, :]))          # nz × K, stationarity columns
        w0 = Float64.(ydual[keep])               # original duals, restricted

        # Relax stationarity to |Gw - rhs| <= eps_stat row-wise. The original
        # duals only satisfy the face equations to solver tolerance (plus the
        # mass of the dropped inactive-row duals), so eps_stat is floored at
        # twice their residual: w0 is feasible by construction and an active-set
        # misidentification degrades to a fallback, never a crash.
        r0 = G * w0 .- rhs
        eps_stat = max.(act_base .* (1 .+ abs.(rhs)), 2 .* abs.(r0))

        # Shared feasible set: [G; -G; -I_ineq] w <= [rhs+eps; -rhs+eps; 0].
        S = sparse(1:n_ineq_keep, 1:n_ineq_keep, fill(-1.0, n_ineq_keep), n_ineq_keep, K)
        A_face = vcat(G, -G, S)
        b_face = vcat(rhs .+ eps_stat, .-rhs .+ eps_stat, zeros(n_ineq_keep))
        face_cones(extra::Int) = Clarabel.SupportedCone[
            Clarabel.NonnegativeConeT(size(A_face, 1) + extra)]
        settings = Clarabel.Settings(
            verbose=false, max_iter=200, tol_gap_abs=1e-10, tol_gap_rel=1e-10)
        good(st) = st == Clarabel.SOLVED || st == Clarabel.ALMOST_SOLVED

        # Stage 1 (LP): maximize λ0 over the face (skipped when λ0 is forced 0).
        λ0_max = 0.0
        w_stage1 = w0
        if obj_pos > 0
            q1 = zeros(K); q1[obj_pos] = -1.0
            s1 = Clarabel.Solver()
            Clarabel.setup!(s1, spzeros(K, K), q1, A_face, b_face, face_cones(0), settings)
            sol1 = Clarabel.solve!(s1)
            good(sol1.status) || return fail("stage1_status_$(sol1.status)")
            w_stage1 = sol1.x
            λ0_max = max(w_stage1[obj_pos], 0.0)
        end

        # Stage 2 (QP): minimize ‖λE‖² over the face with λ0 held at its max.
        # Without equalities the objective is vacuous, so stage 1 already
        # selected the certificate (w0 if λ0 is forced 0 and nothing to pick).
        w_final = w_stage1
        if p > 0
            P2 = sparse(collect((n_ineq_keep + 1):K), collect((n_ineq_keep + 1):K),
                        fill(1.0, p), K, K)
            if obj_pos > 0
                lam_row = sparse([1], [obj_pos], [-1.0], 1, K)
                A2 = vcat(A_face, lam_row)
                b2 = vcat(b_face, -(λ0_max - 1e-9))
            else
                A2 = A_face
                b2 = b_face
            end
            s2 = Clarabel.Solver()
            Clarabel.setup!(s2, P2, zeros(K), A2, b2, face_cones(obj_pos > 0 ? 1 : 0), settings)
            sol2 = Clarabel.solve!(s2)
            good(sol2.status) || return fail("stage2_status_$(sol2.status)")
            w_final = sol2.x
        end

        all(isfinite, w_final) || return fail("nonfinite_reselected_duals")
        λ0_sel = obj_pos > 0 ? max(w_final[obj_pos], 0.0) : 0.0
        λI_sel = zeros(m)
        @inbounds for j in 1:n_ineq_keep
            i = keep[j]
            if 2 <= i <= m + 1
                λI_sel[i - 1] = max(w_final[j], 0.0)
            end
        end
        λE_sel = Float64.(w_final[(n_ineq_keep + 1):K])

        return (ok = true, λ0 = λ0_sel, λI = λI_sel, λE = λE_sel, reason = "")
    catch e
        return fail("exception_$(typeof(e))")
    end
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
    reselect::Bool=false,
)
    error("ConvexSolver requires JuMP which is not yet implemented. Use FrankWolfeSolver instead.")
end
