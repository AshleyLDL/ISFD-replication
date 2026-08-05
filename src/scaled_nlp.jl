using NLPModels
using SparseArrays

"""
    ScaledNLPModel{T, N <: AbstractNLPModel} <: AbstractNLPModel{T, Vector{T}}

Wrapper around an NLPModel that applies gradient-based scaling to objective and constraints.

Scaling factors:
- df = min{1, gmax/||∇f(x0)||∞}
- d(j) = min{1, gmax/||∇c(j)(x0)||∞} for each constraint j
"""
struct ScaledNLPModel{T, N <: AbstractNLPModel{T, Vector{T}}} <: AbstractNLPModel{T, Vector{T}}
    nlp::N
    scale_f::Float64
    scale_c::Vector{Float64}
end

function ScaledNLPModel(nlp::AbstractNLPModel{T, Vector{T}}, gmax::Float64=1.0) where T
    # Compute scaling factors at x0
    x0 = nlp.meta.x0
    
    # Scale objective
    grad_f = grad(nlp, x0)
    grad_f_norm_inf = norm(grad_f, Inf)
    scale_f = min(1.0, gmax / max(grad_f_norm_inf, 1e-14))
    #scale_f = max(scale_f, 1e-14)
    #scale_f = 1.0
    
    # Scale constraints
    J = jac(nlp, x0)
    lcon = nlp.meta.lcon
    ucon = nlp.meta.ucon
    
    m = count(isfinite, ucon) + count(isfinite, lcon)
    scale_c = ones(T, m)
    
    scale_idx = 1
    for i in eachindex(lcon)
        if isfinite(ucon[i])
            grad_c_norm_inf = norm(J[i, :], Inf)
            scale_c[scale_idx] = min(1.0, gmax / max(grad_c_norm_inf, 1e-14))
            scale_idx += 1
        end
        if isfinite(lcon[i])
            grad_c_norm_inf = norm(J[i, :], Inf)
            scale_c[scale_idx] = min(1.0, gmax / max(grad_c_norm_inf, 1e-14))
            scale_idx += 1
        end
    end
    scale_c = ones(T, m)
    return ScaledNLPModel(nlp, scale_f, scale_c)
end

# Delegate metadata access
Base.getproperty(nlp::ScaledNLPModel, s::Symbol) = s === :meta ? getproperty(nlp.nlp, :meta) : getfield(nlp, s)

# Objective function (scaled)
function NLPModels.obj(nlp::ScaledNLPModel, x::AbstractVector)
    return nlp.scale_f * obj(nlp.nlp, x)
end

# Gradient of objective (scaled)
function NLPModels.grad!(nlp::ScaledNLPModel, x::AbstractVector, g::AbstractVector)
    grad!(nlp.nlp, x, g)
    lmul!(nlp.scale_f, g)
    return g
end

# Constraints - build full scaling vector and apply via element-wise multiplication
function NLPModels.cons!(nlp::ScaledNLPModel, x::AbstractVector, c::AbstractVector)
    cons!(nlp.nlp, x, c)
    
    # Build full scaling vector: 1.0 for non-canonical constraints, scale_c[i] for canonical
    lcon = nlp.nlp.meta.lcon
    ucon = nlp.nlp.meta.ucon
    scale_full = ones(length(c))
    
    scale_idx = 1
    for i in eachindex(lcon)
        if isfinite(ucon[i])
            scale_full[i] = nlp.scale_c[scale_idx]
            scale_idx += 1
        end
        if isfinite(lcon[i])
            scale_full[i] = nlp.scale_c[scale_idx]
            scale_idx += 1
        end
    end
    
    # Apply scaling via element-wise multiplication: c .*= scale_full
    c .*= scale_full
    return c
end

# Jacobian - use matrix multiplication: J_scaled = Diagonal(scale_full) * J
function NLPModels.jac(nlp::ScaledNLPModel, x::AbstractVector)
    J = jac(nlp.nlp, x)
    
    # Build full scaling vector: 1.0 for non-canonical rows, scale_c[i] for canonical
    lcon = nlp.nlp.meta.lcon
    ucon = nlp.nlp.meta.ucon
    scale_full = ones(size(J, 1))
    
    scale_idx = 1
    for i in eachindex(lcon)
        if isfinite(ucon[i])
            scale_full[i] = nlp.scale_c[scale_idx]
            scale_idx += 1
        end
        if isfinite(lcon[i])
            scale_full[i] = nlp.scale_c[scale_idx]
            scale_idx += 1
        end
    end
    
    # Apply scaling via diagonal matrix multiplication: J_scaled = Diagonal(scale_full) * J
    # Works efficiently with both dense and sparse matrices
    return Diagonal(scale_full) * J
end
