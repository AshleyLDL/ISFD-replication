# Correctness verification for the drinking-water experiment results.
# Given a solver's final primal point and multipliers, checks everything against
# the ANALYTIC ground truth (no reliance on the paper's numbers):
#
#   optimum:  x* = (0.5, 0.5, 0),  h* = (0.5^1.8, 0, 0),  f* = 0.5^1.8
#   KKT residual:  grad f + J(x)' y - z  = 0   (z: lower-bound multipliers)
#   multiplier set at x* (a = 1.8*0.5^0.8):
#       y4 + y5 = 1,  y1 + y2 + a*y4 = 0,  y1 + y3 + a*y5 = 0,
#       z_x3 = y2 >= 0,  z_h2 = y4 - y6 >= 0,  z_h3 = y5 + y6 >= 0,
#   feasibility, bound signs, complementarity x .* z = 0, and strict
#   complementarity min_i (x_i + z_i) (paper Table 1's metric).
#
# Solvers use different Lagrangian sign conventions, so the stationarity check
# tries all four (+-y, +-z) and reports the best, naming the convention.
#
# Variable order everywhere: v = [x1, x2, x3, h1, h2, h3].

module WaternetVerify

using LinearAlgebra
using Printf

export verify_point, print_report

const THETA = 1.8
const H1STAR = 0.5^THETA          # 0.2871745887492588
const ASTAR = THETA * 0.5^(THETA - 1)

grad_f(v) = [0.0, 0.0, 0.0, 1.0, 0.0, 0.0]

function cons_val(v)
    x1, x2, x3, h1, h2, h3 = v
    p(t) = sign(t) * abs(t)^THETA
    return [x1 + x2 - 1.0,
            x1 + x3 - 0.5,
            x2 - 0.5,
            p(x1) - h1 + h2,
            p(x2) - h1 + h3,
            p(x3) - h2 + h3]
end

function jac(v)
    x1, x2, x3, _, _, _ = v
    dp(t) = THETA * abs(t)^(THETA - 1)
    return [ 1.0     1.0     0.0     0.0  0.0  0.0;
             1.0     0.0     1.0     0.0  0.0  0.0;
             0.0     1.0     0.0     0.0  0.0  0.0;
             dp(x1)  0.0     0.0    -1.0  1.0  0.0;
             0.0     dp(x2)  0.0    -1.0  0.0  1.0;
             0.0     0.0     dp(x3)  0.0 -1.0  1.0]
end

"""
    verify_point(v, y, z; name="solver") -> NamedTuple

`v` final primal point (len 6), `y` equality multipliers (len 6), `z` lower-bound
multipliers (len 6; pass zeros if the solver folds bounds elsewhere — the report
will show it in the stationarity residual).
"""
function verify_point(v, y, z; name::AbstractString = "solver")
    g = grad_f(v); J = jac(v)
    # try the four sign conventions; keep the best
    best = (residual = Inf, convention = "")
    for (sy, sname) in ((1.0, "+y"), (-1.0, "-y")), (sz, zname) in ((1.0, "-z"), (-1.0, "+z"))
        r = norm(g .+ J' * (sy .* y) .- sz .* z, Inf)
        r < best.residual && (best = (residual = r, convention = "$sname,$zname"))
    end
    # re-derive the convention-fixed (yc, zc) for the set-membership checks
    sy = startswith(best.convention, "+") ? 1.0 : -1.0
    sz = endswith(best.convention, "-z") ? 1.0 : -1.0
    yc = sy .* y; zc = sz .* z

    feas = norm(cons_val(v), Inf)
    bound_viol = max(0.0, -minimum(v))
    comp = maximum(abs.(v .* zc))                      # x .* z (lower bounds)
    strict_comp = minimum(v .+ zc)                     # paper's min_i (s_i + y_i)
    primal_err = max(abs(v[1] - 0.5), abs(v[2] - 0.5), abs(v[3]),
                     abs(v[4] - H1STAR), abs(v[5]), abs(v[6]))
    # analytic multiplier-set membership (only meaningful when primal_err small)
    set_eq = max(abs(yc[4] + yc[5] - 1.0),
                 abs(yc[1] + yc[2] + ASTAR * yc[4]),
                 abs(yc[1] + yc[3] + ASTAR * yc[5]))
    set_sign = min(yc[2], yc[4] - yc[6], yc[5] + yc[6])   # all must be >= 0
    return (name = name, stationarity = best.residual, convention = best.convention,
            feasibility = feas, bound_violation = bound_viol, complementarity = comp,
            strict_complementarity = strict_comp, primal_error = primal_err,
            multiplier_set_eq_residual = set_eq, multiplier_set_min_sign = set_sign,
            y_norm = norm(y, Inf), z_norm = norm(z, Inf), f = v[4])
end

function print_report(r; tol = 1e-5)
    ok(b) = b ? "PASS" : "FAIL"
    @printf("=== %s ===\n", r.name)
    @printf("  primal error vs analytic optimum : %.3e  [%s]\n", r.primal_error, ok(r.primal_error <= 1e-4))
    @printf("  objective h1 (target %.10f)      : %.10f\n", H1STAR, r.f)
    @printf("  feasibility ||c(x)||_inf         : %.3e  [%s]\n", r.feasibility, ok(r.feasibility <= tol))
    @printf("  bound violation                  : %.3e  [%s]\n", r.bound_violation, ok(r.bound_violation <= tol))
    @printf("  KKT stationarity residual (%s)  : %.3e  [%s]\n", r.convention, r.stationarity, ok(r.stationarity <= 1e-4 * max(1, r.y_norm)))
    @printf("  complementarity max|x.z|         : %.3e  [%s]\n", r.complementarity, ok(r.complementarity <= 1e-4 * max(1, r.z_norm)))
    @printf("  strict comp. min(x+z)            : %.3e   (>0 = strictly complementary)\n", r.strict_complementarity)
    @printf("  multiplier-set eq residual       : %.3e  [%s]\n", r.multiplier_set_eq_residual, ok(r.multiplier_set_eq_residual <= 1e-3 * max(1, r.y_norm)))
    @printf("  multiplier-set min sign (>=0)    : %.3e  [%s]\n", r.multiplier_set_min_sign, ok(r.multiplier_set_min_sign >= -1e-5 * max(1, r.y_norm)))
    @printf("  ||y||_inf = %.6g   ||z||_inf = %.6g\n\n", r.y_norm, r.z_norm)
end

end # module
