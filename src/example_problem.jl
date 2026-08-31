using ADNLPModels

"""
    create_example_problem(x0::Vector{Float64})

Two-variable example used in the tests, as an ADNLPModel:

    f(x₁,x₂)  = -x₁(x₂+1)
    cI(x₁,x₂) = 10[x₁² - x₂, x₁² + x₁x₂² - 1] ≤ 0
"""
function create_example_problem(x0::Vector{Float64})
    f(x) = -x[1] * (x[2] + 1)
    
    function c(x)
        return [
            10 * (x[1]^2 - x[2]),
            10 * (x[1]^2 + x[1] * x[2]^2 - 1)
        ]
    end
    
    # lcon = -Inf, ucon = 0 encodes c(x) ≤ 0
    nlp = ADNLPModel(
        f,
        x0,
        c,
        fill(-Inf, 2),
        fill(0.0, 2)
    )
    
    return nlp
end
