# Critical re-check triggered by the (H) critique: at ISMFD's own terminal
# iterate on product_redundant(q=2), does a BOUNDED certificate exist?
#   residual with y = (-a, 0):  first coord 2u(a+y1) = 0,  second = |s|.
# If s_terminal <= tol, the bounded certificate exists at the terminal point
# and q>=2 must be reclassified from "impossible" to "reported-branch
# divergence". Also computes the min-norm least-squares multiplier.

include(joinpath(@__DIR__, "families.jl"))
include(joinpath(@__DIR__, "harness.jl"))
using Printf, LinearAlgebra

for (q, tol) in ((2, 1e-6), (3, 1e-6), (2, 1e-8))
    fam = product_redundant(q, 1.0)
    nlp = fam.build([0.5, 0.5])
    solver = build_ismfd(nlp, tol)
    res = ISMFD.solve!(solver)
    x = res.x; u, s = x[1], x[2]
    J = Matrix(jac(nlp, x)); gf = grad(nlp, x)
    # candidate bounded certificate y = (-1, 0)
    yb = [-1.0, 0.0]
    rb = norm(x .- clamp.(x .- (gf .+ J' * yb), nlp.meta.lvar, nlp.meta.uvar), Inf)
    # min-norm least-squares multiplier at the terminal point
    yls = -(J * J' + 1e-18 * I) \ (J * gf)
    rls = norm(x .- clamp.(x .- (gf .+ J' * yls), nlp.meta.lvar, nlp.meta.uvar), Inf)
    # solver's own reported certificate
    e = res.history[end]
    yraw = ISMFD.nlp_constraint_multipliers(nlp, e.lambdaI_raw, e.lambdaE_raw) ./ e.lambda0_raw
    rraw = norm(x .- clamp.(x .- (gf .+ J' * yraw), nlp.meta.lvar, nlp.meta.uvar), Inf)
    @printf("q=%d tol=%.0e: %s it=%d  u=%.2e s=%.2e feas=%.2e\n",
            q, tol, res.status, res.iterations, u, s, feas_norm(nlp, x))
    @printf("   y=(-1,0):    resid=%.2e  (<= tol? %s)\n", rb, rb <= tol ? "YES" : "no")
    @printf("   min-norm LS: resid=%.2e  ||y||=%.2e\n", rls, norm(yls, Inf))
    @printf("   solver dual: resid=%.2e  ||y||=%.2e  lambda0_bar=%.2e\n\n",
            rraw, norm(yraw, Inf), e.lambda0_bar)
end
