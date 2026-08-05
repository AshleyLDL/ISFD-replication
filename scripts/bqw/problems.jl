# Examples 1.1 (P1) and 1.2 (P2) from Birge, Qi & Wei, "A Variant of the
# Topkis-Veinott Method for Solving Inequality Constrained Optimization
# Problems", UMich IOE TR 97-11 (1997) / Appl. Math. Optim. 41 (2000) 309-330.
#
#   P1:  min x1^2 + x2 + x3^2   s.t.  x1 + 5 x3^2 <= 0,   -x1 - x2^5 <= 0
#        unique solution = unique FJ point x* = (0,0,0); NO KKT point exists.
#   P2:  min x1^2 + x2          s.t.  -x1 - x2^5 <= 0,    x1 + x2^2 + x3^2 <= 0
#        unique solution x* = (0,0,0) is FJ-not-KKT; a spurious KKT point
#        sits at xbar = (-1,1,0) with f0 = 2.
#
# Each problem is provided three ways: raw callbacks (for the BQW method),
# an ADNLPModel (for ISMFD), and a JuMP model builder (for Ipopt).

using LinearAlgebra
using ADNLPModels
using JuMP

struct RawProblem
    name::String
    f0::Function          # objective
    g0::Function          # objective gradient
    fI::Function          # constraint values  (m-vector, fi <= 0)
    JI::Function          # constraint Jacobian (m x n)
    x0::Vector{Float64}   # strictly feasible start
    xstar::Vector{Float64}
end

const P1 = RawProblem(
    "P1",
    x -> x[1]^2 + x[2] + x[3]^2,
    x -> [2x[1], 1.0, 2x[3]],
    x -> [x[1] + 5x[3]^2, -x[1] - x[2]^5],
    x -> [1.0        0.0          10x[3];
          -1.0       -5x[2]^4     0.0],
    [-1.0, 2.0, 0.0],           # f1 = -1, f2 = -31: strictly feasible
    [0.0, 0.0, 0.0],
)

const P2 = RawProblem(
    "P2",
    x -> x[1]^2 + x[2],
    x -> [2x[1], 1.0, 0.0],
    x -> [-x[1] - x[2]^5, x[1] + x[2]^2 + x[3]^2],
    x -> [-1.0       -5x[2]^4     0.0;
          1.0        2x[2]        2x[3]],
    [-2.0, 1.2, 0.0],           # f1 = -0.488, f2 = -0.56: strictly feasible
    [0.0, 0.0, 0.0],
)

adnlp(p::RawProblem) = ADNLPModel(p.f0, p.x0, p.fI,
                                  fill(-Inf, length(p.fI(p.x0))),
                                  zeros(length(p.fI(p.x0))))

function jump_model(p::RawProblem)
    m = Model()
    @variable(m, x[j = 1:3], start = p.x0[j])
    if p.name == "P1"
        @objective(m, Min, x[1]^2 + x[2] + x[3]^2)
        @NLconstraint(m, x[1] + 5x[3]^2 <= 0)
        @NLconstraint(m, -x[1] - x[2]^5 <= 0)
    else
        @objective(m, Min, x[1]^2 + x[2])
        @NLconstraint(m, -x[1] - x[2]^5 <= 0)
        @NLconstraint(m, x[1] + x[2]^2 + x[3]^2 <= 0)
    end
    return m, x
end
