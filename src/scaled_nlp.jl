using LinearAlgebra
using NLPModels

"""
    ScaledNLPModel(nlp; gmax = 1.0)

Rescale the OBJECTIVE of `nlp` by the constant

    s = min(1, gmax / ||grad f(x0)||_inf),

the rule Ipopt uses for `nlp_scaling_method = gradient-based` with
`nlp_scaling_max_gradient = gmax`: a problem whose initial objective gradient is
already below `gmax` is left untouched, and no problem ends up with a larger
gradient than before. The reported experiments use `gmax = 1`; Ipopt's own
default is 100, which on some problems leaves the objective steep enough to
drive the model constant M to its ceiling, after which the step length collapses
and the run stalls short of feasibility. Constraints and bounds are NOT touched,
so the feasible set is exactly the original one and x* is unchanged -- the
constant only sets the scale on which the model subproblem trades objective
decrease against constraint violation.

The certificate is NOT computed on this model: `compute_kkt_residual` divides
the objective weight back out (see `obj_scale`), so a reported residual always
refers to the problem as given. Without that, a small `s` would silently relax
the stationarity tolerance by 1/s.
"""
struct ScaledNLPModel{T, N <: AbstractNLPModel{T, Vector{T}}} <: AbstractNLPModel{T, Vector{T}}
    nlp::N
    scale_f::Float64
end

function ScaledNLPModel(nlp::N; gmax::Float64 = 1.0) where {T, N <: AbstractNLPModel{T, Vector{T}}}
    g = norm(grad(nlp, nlp.meta.x0), Inf)
    return ScaledNLPModel{T, N}(nlp, min(1.0, gmax / max(g, 1e-14)))
end

"The constant the objective of `nlp` carries relative to the problem as given."
obj_scale(::AbstractNLPModel) = 1.0
obj_scale(nlp::ScaledNLPModel) = nlp.scale_f

"The problem as given, with no objective rescaling."
base_model(nlp::AbstractNLPModel) = nlp
base_model(nlp::ScaledNLPModel) = nlp.nlp

Base.getproperty(nlp::ScaledNLPModel, s::Symbol) =
    s === :meta ? getproperty(getfield(nlp, :nlp), :meta) : getfield(nlp, s)

NLPModels.obj(nlp::ScaledNLPModel, x::AbstractVector) = nlp.scale_f * obj(nlp.nlp, x)

function NLPModels.grad!(nlp::ScaledNLPModel, x::AbstractVector, g::AbstractVector)
    grad!(nlp.nlp, x, g)
    lmul!(nlp.scale_f, g)
    return g
end

# constraints, Jacobian and Hessian-of-constraints pass through unchanged
NLPModels.cons!(nlp::ScaledNLPModel, x::AbstractVector, c::AbstractVector) = cons!(nlp.nlp, x, c)
NLPModels.jac(nlp::ScaledNLPModel, x::AbstractVector) = jac(nlp.nlp, x)
NLPModels.jprod!(nlp::ScaledNLPModel, x, v, jv) = jprod!(nlp.nlp, x, v, jv)
NLPModels.jtprod!(nlp::ScaledNLPModel, x, v, jtv) = jtprod!(nlp.nlp, x, v, jtv)
