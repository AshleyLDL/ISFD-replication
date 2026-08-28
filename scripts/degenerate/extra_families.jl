# Eight probe instances designed to stress-test the pilot's conclusion:
#   C2: with individually NONVANISHING active gradients, ISMFD tracks a
#       bounded KKT selection from the unbounded multiplier set; Ipopt
#       survives constant degeneracy but drifts under emergent degeneracy.
#   C3: with VANISHING active gradients, bounded trajectory certificates
#       are impossible for any method.
# Every instance carries a preregistered prediction (see conclusion_test.jl).

using ADNLPModels, LinearAlgebra

# E1: opposing pairs, rotated 30 deg off the axes (was axis alignment doing
# the work in opposing_inequalities?). Feasible set {0}; gradients nonzero.
function e1_rotated_opposing()
    th = pi / 6
    R = [cos(th) -sin(th); sin(th) cos(th)]
    v1, v2 = R[:, 1], R[:, 2]
    a = [0.3, 0.7]
    f(x) = dot(a, x)
    c(x) = [dot(v1, x), -dot(v1, x), dot(v2, x), -dot(v2, x)]
    build(x0) = ADNLPModel(f, x0, fill(-2.0, 2), fill(2.0, 2),
                           c, fill(-Inf, 4), zeros(4))
    (name = "e1_rotated_opposing", params = "th=30deg", build = build,
     starts = [[0.5, 0.5]], xstar = [0.0, 0.0], eq_rows = Int[],
     notes = "opposing pairs off-axis; collective, emergent (empty interior)")
end

# E2: three-fold positive dependence at 120 degrees (not a pairwise
# cancellation: v1+v2+v3 = 0 needs all three). Feasible set {0}.
function e2_threefold()
    v = [[1.0, 0.0], [-0.5, sqrt(3)/2], [-0.5, -sqrt(3)/2]]
    a = [0.2, 0.1]
    f(x) = dot(a, x)
    c(x) = [dot(v[i], x) for i in 1:3]
    build(x0) = ADNLPModel(f, x0, fill(-2.0, 2), fill(2.0, 2),
                           c, fill(-Inf, 3), zeros(3))
    (name = "e2_threefold", params = "120deg", build = build,
     starts = [[0.4, -0.3]], xstar = [0.0, 0.0], eq_rows = Int[],
     notes = "3-term positive dependence; collective, emergent")
end

# E3: redundant equalities with extreme scale spread alpha = (1, 1e6):
# constant degeneracy, but badly scaled duplicate rows.
function e3_extreme_scale()
    alpha = [1.0, 1e6]
    f(x) = x[1] + 0.5 * (x[2] - 1.0)^2
    c(x) = [alpha[j] * x[1] for j in 1:2]
    build(x0) = ADNLPModel(f, x0, fill(-2.0, 2), fill(2.0, 2),
                           c, zeros(2), zeros(2))
    (name = "e3_extreme_scale", params = "alpha=1;1e6", build = build,
     starts = [[0.5, 0.0]], xstar = [0.0, 1.0], eq_rows = [1, 2],
     notes = "parallel equalities, 6 orders apart; constant degeneracy")
end

# E4: externally tangent SPHERES in R^3 (dimension probe of tangent_circles).
function e4_tangent_spheres()
    r, gamma = 1.0, 1.0
    f(x) = -gamma * (x[1] - r)^2 + x[2]^2 + x[3]^2
    c(x) = [sum(abs2, x) - r^2,
            (x[1] - 2r)^2 + x[2]^2 + x[3]^2 - r^2]
    build(x0) = ADNLPModel(f, x0, fill(-4.0, 3), fill(4.0, 3),
                           c, fill(-Inf, 2), zeros(2))
    (name = "e4_tangent_spheres", params = "r=1,R3", build = build,
     starts = [[0.5, 0.4, 0.3]], xstar = [r, 0.0, 0.0], eq_rows = Int[],
     notes = "single-point feasible set in R^3; collective, emergent")
end

# E5: equality x1 = 0 plus the redundant opposite inequality -x1 <= 0.
# Mixed type, linear, constant degeneracy; the inequality is identically
# active on the feasible manifold (no strict interior for the barrier).
function e5_eq_plus_redundant_ineq()
    f(x) = x[1] + 0.5 * (x[2] - 1.0)^2
    c(x) = [x[1], -x[1]]
    build(x0) = ADNLPModel(f, x0, fill(-2.0, 2), fill(2.0, 2),
                           c, [0.0, -Inf], [0.0, 0.0])   # row1 eq, row2 ineq
    (name = "e5_eq_redundant_ineq", params = "h:x1=0;g:-x1<=0", build = build,
     starts = [[0.5, 0.0]], xstar = [0.0, 1.0], eq_rows = [1],
     notes = "constant linear degeneracy, but the barrier sees slack == 0")
end

# E6: min x1 + 0.5 x2^2  s.t.  x1^2 = 0.  KKT multipliers DO NOT EXIST
# (grad f = (1,0) not in span of the vanished gradient): tier-III control,
# genuine FJ-only point. lambda0 -> 0 is the CORRECT report here.
function e6_kkt_empty()
    f(x) = x[1] + 0.5 * x[2]^2
    c(x) = [x[1]^2]
    build(x0) = ADNLPModel(f, x0, fill(-2.0, 2), fill(2.0, 2),
                           c, zeros(1), zeros(1))
    (name = "e6_kkt_empty", params = "h=x1^2", build = build,
     starts = [[0.5, 0.5]], xstar = [0.0, 0.0], eq_rows = [1],
     notes = "KKT set EMPTY (FJ-only); vanishing gradient + grad f outside span")
end

# E7: partial vanishing: h1 = x1 + x2 (nonzero gradient), h2 = x1^2
# (vanishing), f = x1 + x2 so grad f is covered by the NONVANISHING row.
# Bounded certificates exist along trajectories (y1 = -1, y2 = 0 works
# up to O(u) residual): does ISMFD find them?
function e7_partial_vanishing()
    f(x) = x[1] + x[2]
    c(x) = [x[1] + x[2], x[1]^2]
    build(x0) = ADNLPModel(f, x0, fill(-2.0, 2), fill(2.0, 2),
                           c, zeros(2), zeros(2))
    (name = "e7_partial_vanishing", params = "h1=x1+x2;h2=x1^2", build = build,
     starts = [[0.5, -0.3]], xstar = [0.0, 0.0], eq_rows = [1, 2],
     notes = "one row vanishes, grad f certified through the healthy row")
end

# E8: NEGATIVE CONTROL. min -x1 + 0.5 x2^2 s.t. x1 <= 0 twice: duplicated
# SAME-direction inequalities. LICQ fails but MFCQ HOLDS (d = (-1,0)):
# multiplier set = bounded segment {mu1+mu2=1}. Instruments must report
# bounded; both solvers should behave.
function e8_control_bounded()
    f(x) = -x[1] + 0.5 * x[2]^2
    c(x) = [x[1], x[1]]
    build(x0) = ADNLPModel(f, x0, fill(-2.0, 2), fill(2.0, 2),
                           c, fill(-Inf, 2), zeros(2))
    (name = "e8_control_bounded", params = "x1<=0 twice", build = build,
     starts = [[-0.5, 0.5]], xstar = [0.0, 0.0], eq_rows = Int[],
     notes = "MFCQ holds despite duplication: bounded multiplier segment")
end

EXTRA_FAMILIES() = [e1_rotated_opposing(), e2_threefold(), e3_extreme_scale(),
                    e4_tangent_spheres(), e5_eq_plus_redundant_ineq(),
                    e6_kkt_empty(), e7_partial_vanishing(), e8_control_bounded()]
