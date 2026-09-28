# Drinking-water network optimization from
#   G. Haeser, O. Hinder, Y. Ye, "On the behavior of Lagrange multipliers in
#   convex and nonconvex infeasible interior point methods", Math. Program.
#   186 (2021) 257-288  [HaeserHinderYe2021 in docs/references.bib].
# 3-node, 3-pipe toy where MFCQ fails at the (physically meaningful) optimum, so
# the Lagrange-multiplier set is unbounded and IPMs that reduce primal feasibility
# too fast let ||y||_inf blow up. Used to compare the dual trajectories of
# ISMFD and IPOPT.
#
# IMPORTANT -- we reproduce the AUTHORS' CODE instance (build_drink() in
# github.com/ohinder/lagrange-multipliers-behavior, results/results.jl), NOT the
# printed eq. (27). The paper's eq. (27) prints constants (supply 2, demands 1,1)
# but the code uses (supply 1, demands 0.5, 0.5). Only the code instance matches
# the paper's reported optimum h1 = 0.5^1.8 = 0.287 ~ 0.29 and Table 1's dual
# magnitudes. (The eq. (27) constants are the typo, not the 0.29.)
#
# Code instance, variables x = [x1,x2,x3, h1,h2,h3]  (all >= 0):
#   min  h1
#   s.t. x1 + x2       = 1.0          flow balance
#        x1 +      x3  = 0.5
#             x2       = 0.5
#        x1^1.8 - h1 + h2 = 0         friction loss (theta = 1.8)
#        x2^1.8 - h1 + h3 = 0
#        x3^1.8 - h2 + h3 = 0
#
# Optimum: x* = (0.5, 0.5, 0), h* = (0.5^1.8, 0, 0) = (0.287.., 0, 0).
# Degeneracy (why MFCQ fails): at x3 = 0 the friction term d/dx (x3^1.8) = 1.8*x3^0.8
# -> 0, so the Jacobian row for the third loss constraint loses its x3 direction,
# the active-constraint gradients become dependent, and the multiplier set is
# unbounded.

using NLPModels
using ADNLPModels
using JuMP

const THETA = 1.8

# Sign-preserving pressure loss: equals x^1.8 for x >= 0 (all flows here) but is
# real and AD-safe for x < 0, with the vanishing derivative at 0 that creates the
# degeneracy. Matches `x^theta` from the authors' code on the feasible region.
ploss(x) = sign(x) * abs(x)^THETA

"Analytic optimum, for validation. Order [x1,x2,x3,h1,h2,h3]."
const WATERNET_XSTAR = [0.5, 0.5, 0.0, 0.5^THETA, 0.0, 0.0]

"Build the drinking-water problem as an ADNLPModel (feeds ISMFD).
Both solvers start from the same point, w0 = 1e-2 * ones(6): this default and
the `start` values of `waternet_jump` below."
function waternet_nlp(; x0 = fill(1e-2, 6))
    f(v) = v[4]                                       # minimize h1
    function c(v)
        x1, x2, x3, h1, h2, h3 = v
        return [ x1 + x2 - 1.0,                       # flow balance
                 x1 + x3 - 0.5,
                 x2 - 0.5,
                 ploss(x1) - h1 + h2,                 # friction losses
                 ploss(x2) - h1 + h3,
                 ploss(x3) - h2 + h3 ]
    end
    lvar = zeros(6); uvar = fill(Inf, 6)              # x, h >= 0
    lcon = zeros(6); ucon = zeros(6)                  # all equalities
    return ADNLPModel(f, x0, lvar, uvar, c, lcon, ucon; name = "waternet")
end

"Build the identical instance as a JuMP model (feeds IPOPT). Fresh each call so
the max_iter sweep starts clean.
The `start` values give Ipopt the same w0 = 1e-2 * ones(6) that ISMFD is given.
They are numerically inert: with a lower bound of 0 and the default
bound_push = 1e-2, Ipopt lifts an unset start of 0 to exactly 1e-2, so the run
is the one the earlier versions of this file produced. Verified on the campaign
platform, see the start-point note in scripts/waternet/README.md."
function waternet_jump()
    m = Model()
    @variable(m, x[1:3] >= 0.0, start = 1e-2)
    @variable(m, h[1:3] >= 0.0, start = 1e-2)
    @objective(m, Min, h[1])
    @constraint(m, x[1] + x[2] == 1.0)
    @constraint(m, x[1] + x[3] == 0.5)
    @constraint(m, x[2] == 0.5)
    @NLconstraint(m, x[1]^THETA - h[1] + h[2] == 0.0)
    @NLconstraint(m, x[2]^THETA - h[1] + h[3] == 0.0)
    @NLconstraint(m, x[3]^THETA - h[2] + h[3] == 0.0)
    return m
end

"""
    ismfd_dual_trajectory(result) -> (iters, ynorm, lambda0)

Per-iteration max Lagrange multiplier `||y_k||_inf` from an ISMFD `solve!` result,
where `y_k = [lambdaI_bar; lambdaE_bar] / lambda0_bar` -- all six waternet
constraints are equalities, so their multipliers live in `lambdaE_bar`
(`lambdaI_bar` covers inequality rows and is empty here).
`lambda0` (the Fritz-John objective multiplier) is returned too: if it drifts to 0
the iterate heads to an FJ (not KKT) point, which inflates ||y||.
"""
function ismfd_dual_trajectory(result)
    h = result.history
    iters   = [it.iter       for it in h]
    lambda0 = [it.lambda0_bar for it in h]
    ynorm = map(h) do it
        lam = vcat(collect(it.lambdaI_bar), collect(it.lambdaE_bar))
        it.lambda0_bar > 1e-12 ? maximum(abs, lam ./ it.lambda0_bar) : Inf
    end
    return iters, ynorm, lambda0
end
