"""
Example problem from the problem statement using automatic differentiation.

f(x₁,x₂) = -x₁(x₂+1)

cI(x₁,x₂) = 10[x₁² - x₂, x₁² + x₁x₂² - 1]

with various initial values.
"""

using ADNLPModels

"""
    create_example_problem(x0::Vector{Float64})

Creates an ADNLPModel for the example problem from the problem statement using automatic differentiation.

The problem is:
- Objective: f(x₁,x₂) = -x₁(x₂+1)
- Constraints: cI(x) ≤ 0 where cI(x₁,x₂) = 10[x₁² - x₂, x₁² + x₁x₂² - 1]
"""
function create_example_problem(x0::Vector{Float64})
    # Define objective function
    f(x) = -x[1] * (x[2] + 1)
    
    # Define constraint function (should be ≤ 0)
    function c(x)
        return [
            10 * (x[1]^2 - x[2]),
            10 * (x[1]^2 + x[1] * x[2]^2 - 1)
        ]
    end
    
    # Create ADNLPModel with inequality constraints
    # lcon = -Inf, ucon = 0 means c(x) ≤ 0
    nlp = ADNLPModel(
        f,
        x0,
        c,
        fill(-Inf, 2),  # lower bounds on constraints
        fill(0.0, 2)    # upper bounds on constraints (c(x) ≤ 0)
    )
    
    return nlp
end
