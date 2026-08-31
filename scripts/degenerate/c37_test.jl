# The 37th cell: KKT set EMPTY with NONVANISHING active gradients.
#   min x2  s.t.  x1 = 0,  x1 - x2^2 = 0,  box [-2,2]^2
# Feasible = {(0,0)}; grad h1 = (1,0) and grad h2 = (1,-2x2)|_(0,0) = (1,0)
# are nonzero and parallel; grad f = (0,1) lies outside their span, so
# Lambda(x*) = emptyset WITHOUT any vanishing gradient.
# Conclusion predicts branch (B): lambda0 -> 0 (no KKT multiplier exists).

include(joinpath(@__DIR__, "families.jl"))
include(joinpath(@__DIR__, "harness.jl"))
include(joinpath(@__DIR__, "validation.jl"))
using Printf, LinearAlgebra

fam = (name = "c37_kkt_empty_nonvanish", params = "x1=0;x1-x2^2=0",
       build = z -> ADNLPModel(x -> x[2], z, fill(-2.0, 2), fill(2.0, 2),
                               x -> [x[1], x[1] - x[2]^2], zeros(2), zeros(2)),
       starts = [[0.5, 0.5]], xstar = [0.0, 0.0], eq_rows = [1, 2], notes = "")

nlp = fam.build(copy(fam.starts[1]))
println("--- instruments at x* ---")
@printf("feas(x*) = %.1e\n", feas_norm(nlp, fam.xstar))
Je = eq_jacobian(nlp, fam.xstar)
@printf("rank(J_eq) = %d of %d rows (row norms %.1f, %.1f)\n",
        sum(svdvals(Je) .> 1e-8), size(Je, 1), norm(Je[1, :]), norm(Je[2, :]))
gf = grad(nlp, fam.xstar)
yls = -((Je * Je' + 1e-12 * I) \ (Je * gf))
@printf("min_y ||grad f + Je^T y|| = %.4f  (> 0 means Lambda(x*) is EMPTY)\n",
        norm(gf .+ Je' * yls))
@printf("MFCQ-LP t* = %.2e, recession-LP = %.2e\n",
        mfcq_lp(nlp, fam.xstar), unbounded_mult_direction(nlp, fam.xstar))

println("--- solves (tol = 1e-6, sweep configuration) ---")
for (label, go) in [
    ("ISMFD",      () -> run_ismfd(fam.build(copy(fam.starts[1])), 1e-6, 1.0)),
    ("IPOPT",      () -> run_ipopt(fam.build(copy(fam.starts[1])), 1e-6, 1.0; brf0 = false, lm = false)),
    ("IPOPT_brf0", () -> run_ipopt(fam.build(copy(fam.starts[1])), 1e-6, 1.0; brf0 = true,  lm = false))]
    out = go(); last = out.rows[end]
    mult = label == "ISMFD" ? last.kkt_rescaled_norm :
           max(last.cons_mult_norm, last.bound_mult_norm)
    lam0 = label == "ISMFD" ? (@sprintf("%.4f", out.lambda0_terminal)) : "-"
    @printf("%-11s %-13s it=%-6d feas=%.1e  mult=%.2e  lambda0_bar=%s\n",
            label, out.status, out.iters, last.feas, mult, lam0)
end
