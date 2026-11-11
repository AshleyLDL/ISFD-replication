# ============================================================================
#  Curvature-enhanced variant of the ISFD solver (`second_order = true`).
#
#  The scalar-regularized formulation solves, at x_k, the regularized
#  max-model subproblem
#
#      min_d  p_k(d) + (M_k/2)||d||^2   s.t.  l <= x_k+d <= u,  J_h d = rhs
#
#  where p_k is the epigraph max-model of the objective and inequality rows.
#  This file adds the option to replace the scalar regularization M_k I by
#
#      Q_k = M_k I + B_k,
#
#  where B_k is the Hessian of the local Lagrangian (curvature), giving an
#  SQP-like step. The nonsmooth psi0 is deliberately kept OUT of B_k (it stays
#  in the existing model/prox structure). M_k I remains the safeguard: the
#  warm-start M_k carries the eigenvalue floor max{M, eig_floor - lambda_min(B_k)}
#  (applied at the start of find_M_and_solve_subproblem! in solver.jl) so that
#  Q_k stays positive definite.
#
#  The acceptance tests are NOT the scalar ones. In this arm the quadratic term
#  of the descent and equality tests is d'Q_k(M)d = d'B_k d + M||d||^2 rather
#  than M||d||^2 (the `second_order` branches of those tests in
#  find_M_and_solve_subproblem!), while the feasibility test is the same in both
#  arms. A failed test doubles M and re-solves with the same B_k. There is no
#  fallback to a scalar step.
#
#  B_k is built from the multipliers of the previous ACCEPTED main step
#  (stored in solver.so_prev_λ0/λI/λE on acceptance, and turned into B_k by
#  build_lagrangian_hessian at the start of find_M_and_solve_subproblem!).
#  In this arm that step was itself solved with Q = M I + B, so the
#  multipliers come from a curvature-enhanced subproblem, not a
#  scalar-regularized one. Only the first step is scalar, since B is absent
#  until a step has been accepted.
#
#  This file is `include`d by src/ISFD.jl AFTER solver.jl, so it shares the ISFD
#  module scope: `solve_subproblem`, `split_constraint_values`, `is_equality_bound`,
#  `F_value` and the solver fields are all directly visible.
# ============================================================================

using LinearAlgebra

# ----------------------------------------------------------------------------
# Map the split model multipliers (λI for the inequality rows, λE for the
# equality rows -- in the order produced by `split_constraint_values`) back to a
# single per-NLP-constraint multiplier vector y such that
#
#     sum_i  y_i * ∇²c_i(x)  ==  sum over g-rows λI * ∇²g  +  sum over h-rows λE * ∇²h
#
# using the exact sign conventions of `split_constraint_jacobian`:
#   equality  (lcon==ucon):  h  = c_i - ucon   ⇒ ∇²h = +∇²c_i   ⇒ coeff +λE
#   ineq upper (c_i<=ucon):  g  = c_i - ucon   ⇒ ∇²g = +∇²c_i   ⇒ coeff +λI
#   ineq lower (c_i>=lcon):  g  = lcon - c_i   ⇒ ∇²g = -∇²c_i   ⇒ coeff -λI
# ----------------------------------------------------------------------------
function nlp_constraint_multipliers(nlp::AbstractNLPModel,
                                    λI::AbstractVector, λE::AbstractVector)
    lcon = nlp.meta.lcon
    ucon = nlp.meta.ucon
    y = zeros(Float64, length(lcon))
    ig = 1  # cursor into λI (inequality model rows)
    ih = 1  # cursor into λE (equality  model rows)
    @inbounds for i in eachindex(lcon)
        if is_equality_bound(lcon[i], ucon[i])
            ih <= length(λE) && (y[i] += λE[ih]); ih += 1
        else
            if isfinite(ucon[i])
                ig <= length(λI) && (y[i] += λI[ig]); ig += 1
            end
            if isfinite(lcon[i])
                ig <= length(λI) && (y[i] -= λI[ig]); ig += 1
            end
        end
    end
    return y
end

# ----------------------------------------------------------------------------
# Evaluate the Lagrangian Hessian  obj_weight*∇²f + Σ y_i ∇²c_i. Returns a dense
# Symmetric matrix, or `nothing` if second derivatives are unavailable (⇒ caller
# uses B=0 and the step reduces to the first-order step).
# ----------------------------------------------------------------------------
function lagrangian_hessian_eval(nlp::AbstractNLPModel, x::AbstractVector,
                                 y::AbstractVector, obj_weight::Float64)
    try
        # hess of a rescaled model would carry s on the objective block only;
        # ask the base model with the weight folded in instead.
        H = hess(base_model(nlp), x, y;
                 obj_weight = obj_weight * obj_scale(nlp))   # lower-triangular symmetric storage
        return Symmetric(Matrix(H), :L)
    catch
        return nothing                            # no exact Hessian ⇒ B = 0
    end
end

# ----------------------------------------------------------------------------
# build_lagrangian_hessian:  B_k from the FIRST-ORDER subproblem multipliers.
#   normalize = :fritzjohn  → use (λ0, λI, λE) as returned (max-model / FSQP:
#                             λ0 + ΣλI = 1, so λ0 may be < 1). obj_weight = λ0.
#   normalize = :kkt        → divide by λ0 (KKT multipliers): obj_weight = 1,
#                             λI/λ0, λE/λ0. Returns `nothing` if λ0 ≈ 0 (a
#                             genuine Fritz-John point, where KKT is undefined).
# psi0 is NOT included in B_k (kept in the model/prox structure).
# ----------------------------------------------------------------------------
function build_lagrangian_hessian(nlp::AbstractNLPModel, x::AbstractVector,
                                  λ0::Float64, λI::AbstractVector, λE::AbstractVector;
                                  normalize::Symbol = :fritzjohn)
    obj_weight = λ0
    sg = λI
    sh = λE
    if normalize === :kkt
        (isfinite(λ0) && λ0 > 1e-12) || return nothing
        obj_weight = 1.0
        sg = λI ./ λ0
        sh = λE ./ λ0
    elseif normalize !== :fritzjohn
        error("normalize must be :fritzjohn or :kkt (got $normalize).")
    end
    y = nlp_constraint_multipliers(nlp, sg, sh)
    return lagrangian_hessian_eval(nlp, x, y, obj_weight)
end
