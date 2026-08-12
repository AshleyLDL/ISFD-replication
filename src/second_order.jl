# ============================================================================
#  Optional SECOND-ORDER extension for the IS-MFD / FSQP solver.
#
#  The first-order method solves, at x_k, the regularized max-model subproblem
#
#      min_d  p_k(d) + (M_k/2)||d||^2   s.t.  l <= x_k+d <= u,  J_h d = rhs
#
#  where p_k is the epigraph max-model of the objective and inequality rows.
#  This file adds the option to replace the SCALAR regularization M_k I by
#
#      Q_k = M_k I + B_k,
#
#  where B_k is the Hessian of the LOCAL LAGRANGIAN (curvature), giving an SQP-like
#  second-order step. The nonsmooth psi0 is deliberately kept OUT of B_k (it stays
#  in the existing model/prox structure). M_k I remains the safeguard: we raise M_k
#  until Q_k is positive definite, and we only accept the second-order step if it
#  passes the SAME true nonlinear tests as the first-order step; otherwise we fall
#  back to the first-order step d_L.
#
#  Circularity is avoided (Approach A): B_k is built from the multipliers of the
#  FIRST-ORDER subproblem (already solved with M_k I), NOT from the second-order one.
#
#  This file is `include`d by src/ISMFD.jl AFTER solver.jl, so it shares the ISMFD
#  module scope: `solve_subproblem`, `split_constraint_values`, `is_equality_bound`,
#  `F_value`, `ScaledNLPModel`, and the solver fields are all directly visible.
# ============================================================================

using LinearAlgebra

# ----------------------------------------------------------------------------
# Map the split model multipliers (λI for the inequality rows, λE for the
# equality rows — in the order produced by `split_constraint_values`) back to a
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
# Evaluate the Lagrangian Hessian  obj_weight*∇²f + Σ y_i ∇²c_i  on the model the
# solver actually holds (which may be a ScaledNLPModel that scales the objective
# by scale_f and leaves constraints unscaled). Returns a dense Symmetric matrix,
# or `nothing` if second derivatives are unavailable (⇒ caller uses B=0 and the
# step reduces to the first-order step).
# ----------------------------------------------------------------------------
function lagrangian_hessian_eval(nlp::AbstractNLPModel, x::AbstractVector,
                                 y::AbstractVector, obj_weight::Float64)
    base = nlp
    owb  = obj_weight
    if nlp isa ScaledNLPModel
        # constraints are unscaled here (scale_c ≡ 1); objective scaled by scale_f
        all(isapprox.(nlp.scale_c, 1.0)) ||
            error("second-order step assumes unscaled constraints (scale_c ≡ 1).")
        base = nlp.nlp
        owb  = obj_weight * nlp.scale_f
    end
    try
        H = hess(base, x, y; obj_weight = owb)   # lower-triangular symmetric storage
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
