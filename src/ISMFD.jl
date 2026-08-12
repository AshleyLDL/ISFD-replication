module ISMFD

using LinearAlgebra
using NLPModels
using ADNLPModels

# Export main types and functions
export AbstractSubproblemSolver, AbstractRestorationSolver
export FrankWolfeSolver, ClarabelSolver, ConvexSolver
export GaussNewtonSolver, ProximalGradientSolver, ProxLinearSolver
export ISMFDSolver, solve!
export create_example_problem
export ScaledNLPModel, obj_scale, base_model
export AbstractPsi0, NoPsi0, L1Psi0, psi0_value, psi0_prox, psi0_clarabel

# Include submodules
include("scaled_nlp.jl")
include("psi0.jl")          # ψ₀ hook: must precede subproblem.jl / solver.jl
include("subproblem.jl")
include("restoration.jl")
include("solver.jl")
include("second_order.jl")  # curvature-enhanced variant (Approach B)
include("example_problem.jl")

# second-order option surface
export build_lagrangian_hessian

end # module
