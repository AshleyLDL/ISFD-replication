using NLPModels
using SparseArrays

"""
    InequalityNLP{T, N <: AbstractNLPModel{T, Vector{T}}} <: AbstractNLPModel{T, Vector{T}}

Wrapper around an NLPModel that reformulates all constraints as leq constraints (cI(x) ≤ 0).

For each constraint in the original problem:
- If lcon[i] ≤ c[i](x) ≤ ucon[i], create:
  - g[j](x) = c[i](x) - ucon[i] ≤ 0 (if ucon[i] is finite)
  - g[k](x) = lcon[i] - c[i](x) ≤ 0 (if lcon[i] is finite)

This creates a problem with only inequality constraints and no bounds.
"""
struct InequalityNLP{T, N <: AbstractNLPModel{T, Vector{T}}} <: AbstractNLPModel{T, Vector{T}}
    nlp::N
    # Map from inequality constraint index to (original_constraint_index, constraint_type)
    # constraint_type: :upper for c[i] - u[i] ≤ 0, :lower for l[i] - c[i] ≤ 0
    constraint_map::Vector{Tuple{Int, Symbol}}
end

function InequalityNLP(nlp::AbstractNLPModel{T, Vector{T}}) where T
    # Build constraint map
    lcon = nlp.meta.lcon
    ucon = nlp.meta.ucon
    constraint_map = Tuple{Int, Symbol}[]
    
    for i in eachindex(lcon)
        if isfinite(ucon[i])
            push!(constraint_map, (i, :upper))
        end
        if isfinite(lcon[i])
            push!(constraint_map, (i, :lower))
        end
    end
    
    return InequalityNLP(nlp, constraint_map)
end

# Override metadata access - return modified metadata
function Base.getproperty(nlp::InequalityNLP, s::Symbol)
    if s === :meta
        # Create modified metadata object
        original_meta = getproperty(nlp.nlp, :meta)
        m_ineq = length(nlp.constraint_map)
        
        # Create a simple metadata view
        return (
            nvar=original_meta.nvar,
            ncon=m_ineq,
            x0=original_meta.x0,
            lvar=original_meta.lvar,
            uvar=original_meta.uvar,
            lcon=fill(-Inf, m_ineq),
            ucon=zeros(m_ineq),
            nnzj=original_meta.nnzj,
            name=original_meta.name,
        )
    else
        return getfield(nlp, s)
    end
end

# Objective function (unchanged)
function NLPModels.obj(nlp::InequalityNLP, x::AbstractVector)
    return obj(nlp.nlp, x)
end

# Gradient of objective (unchanged)
function NLPModels.grad!(nlp::InequalityNLP, x::AbstractVector, g::AbstractVector)
    return grad!(nlp.nlp, x, g)
end

# Constraints in inequality form: cI(x) ≤ 0
function NLPModels.cons!(nlp::InequalityNLP{T}, x::AbstractVector, g::AbstractVector) where T
    # Evaluate original constraints
    c = zeros(T, length(nlp.nlp.meta.lcon))
    cons!(nlp.nlp, x, c)
    
    lcon = nlp.nlp.meta.lcon
    ucon = nlp.nlp.meta.ucon
    
    # Fill inequality constraints
    g_idx = 1
    for (orig_idx, constraint_type) in nlp.constraint_map
        if constraint_type == :upper
            # g[g_idx] = c[orig_idx] - ucon[orig_idx] ≤ 0
            g[g_idx] = c[orig_idx] - ucon[orig_idx]
        else  # :lower
            # g[g_idx] = lcon[orig_idx] - c[orig_idx] ≤ 0
            g[g_idx] = lcon[orig_idx] - c[orig_idx]
        end
        g_idx += 1
    end
    
    return g
end

# Jacobian in inequality form
function NLPModels.jac(nlp::InequalityNLP, x::AbstractVector)
    # Get original Jacobian
    J_orig = jac(nlp.nlp, x)
    
    # Create inequality Jacobian
    m_ineq = length(nlp.constraint_map)
    J_ineq = zeros(m_ineq, size(J_orig, 2))
    
    lcon = nlp.nlp.meta.lcon
    ucon = nlp.nlp.meta.ucon
    
    g_idx = 1
    for (orig_idx, constraint_type) in nlp.constraint_map
        if constraint_type == :upper
            # Jacobian of (c[orig_idx] - ucon[orig_idx]) = Jacobian of c[orig_idx]
            J_ineq[g_idx, :] = J_orig[orig_idx, :]
        else  # :lower
            # Jacobian of (lcon[orig_idx] - c[orig_idx]) = -Jacobian of c[orig_idx]
            J_ineq[g_idx, :] = -J_orig[orig_idx, :]
        end
        g_idx += 1
    end
    
    return sparse(J_ineq)
end

# Jacobian-vector product
function NLPModels.jprod!(nlp::InequalityNLP{T}, x::AbstractVector, v::AbstractVector, jv::AbstractVector) where T
    # Get original Jacobian-vector product
    jv_orig = zeros(T, length(nlp.nlp.meta.lcon))
    jprod!(nlp.nlp, x, v, jv_orig)
    
    lcon = nlp.nlp.meta.lcon
    ucon = nlp.nlp.meta.ucon
    
    g_idx = 1
    for (orig_idx, constraint_type) in nlp.constraint_map
        if constraint_type == :upper
            jv[g_idx] = jv_orig[orig_idx]
        else  # :lower
            jv[g_idx] = -jv_orig[orig_idx]
        end
        g_idx += 1
    end
    
    return jv
end

# Transposed Jacobian-vector product
function NLPModels.jtprod!(nlp::InequalityNLP{T}, x::AbstractVector, v::AbstractVector, jtv::AbstractVector) where T
    # Build scaled v for original problem
    v_orig = zeros(T, length(nlp.nlp.meta.lcon))
    
    lcon = nlp.nlp.meta.lcon
    ucon = nlp.nlp.meta.ucon
    
    g_idx = 1
    for (orig_idx, constraint_type) in nlp.constraint_map
        if constraint_type == :upper
            v_orig[orig_idx] = v[g_idx]
        else  # :lower
            v_orig[orig_idx] = -v[g_idx]
        end
        g_idx += 1
    end
    
    return jtprod!(nlp.nlp, x, v_orig, jtv)
end
