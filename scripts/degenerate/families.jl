# Degenerate multiplier families: problem generators.
#
# Every generator returns a NamedTuple
#   (name, params, build, starts, xstar, eq_rows, notes)
# where `build(x0)` is an ADNLPModel with THE formulation shared verbatim by
# every solver in the harness (identical objective, constraints, bounds,
# starting point), `xstar` is the known solution used by the validation
# tests, and `eq_rows` indexes the equality rows of the constraint vector.
#
# Sign conventions: inequality rows are written as c_i(x) <= 0
# (lcon = -Inf, ucon = 0); equality rows have lcon = ucon = 0.

using ADNLPModels, LinearAlgebra

# Signed power keeps head-loss terms defined for the slightly negative x that
# Ipopt's default bound relaxation can produce; for x >= 0 it is exactly x^p.
signed_pow(t, p) = sign(t) * abs(t)^p

# ---------------------------------------------------------------------------
# 1. product_redundant(q, a):
#    min a*u^q + 0.5*s^2   s.t.  u^q = 0,  s*u^q = 0,   box [-2,2]^2
#    Solution (0,0). For q = 1 the Jacobian rows {(1,0),(s,u)} are dependent
#    at the solution; for q >= 2 both rows vanish. MFCQ fails for every q.
# ---------------------------------------------------------------------------
function product_redundant(q::Int, a::Float64)
    f(x) = a * x[1]^q + 0.5 * x[2]^2
    c(x) = [x[1]^q, x[2] * x[1]^q]
    build(x0) = ADNLPModel(f, x0, fill(-2.0, 2), fill(2.0, 2),
                           c, zeros(2), zeros(2))
    (name = "product_redundant", params = "q=$q,a=$a", build = build,
     starts = [[0.5, 0.5], [-1.0, 1.5]],
     xstar = [0.0, 0.0], eq_rows = [1, 2],
     notes = "unbounded multiplier set; PL ratio ~ q^2 u^(2q-2) on s=0 slice")
end

# ---------------------------------------------------------------------------
# 2. opposing_inequalities(d):
#    min a'x, a_i = (-1)^(i+1)/d   s.t.  x_i <= 0 and -x_i <= 0,  box [-2,2]^d
#    Feasible set {0}; every pair of active gradients (e_i, -e_i) opposes,
#    so MFCQ fails; the multiplier set is an unbounded polyhedron.
# ---------------------------------------------------------------------------
function opposing_inequalities(d::Int)
    a = [(-1.0)^(i + 1) / d for i in 1:d]
    f(x) = dot(a, x)
    c(x) = vcat([x[i] for i in 1:d], [-x[i] for i in 1:d])
    build(x0) = ADNLPModel(f, x0, fill(-2.0, d), fill(2.0, d),
                           c, fill(-Inf, 2d), zeros(2d))
    (name = "opposing_inequalities", params = "d=$d", build = build,
     starts = [fill(0.5, d), [1.5, -1.0, 0.5, -0.25][1:min(4, d)] |>
               v -> length(v) < d ? vcat(v, fill(0.25, d - length(v))) : v],
     xstar = zeros(d), eq_rows = Int[],
     notes = "x*=0; opposing active gradients; min-norm multiplier ~ |a|")
end

# ---------------------------------------------------------------------------
# 3. tangent_circles(r, gamma):
#    min -gamma*(x1-r)^2 + x2^2
#    s.t. x1^2 + x2^2 <= r^2,  (x1-2r)^2 + x2^2 <= r^2
#    The circles touch only at (r, 0): a single-point feasible set with
#    opposing active gradients (2r,0) and (-2r,0). grad f(x*) = 0, so the
#    multiplier set is the unbounded ray {(t,t): t >= 0}.
# ---------------------------------------------------------------------------
function tangent_circles(r::Float64, gamma::Float64)
    f(x) = -gamma * (x[1] - r)^2 + x[2]^2
    c(x) = [x[1]^2 + x[2]^2 - r^2,
            (x[1] - 2r)^2 + x[2]^2 - r^2]
    build(x0) = ADNLPModel(f, x0, fill(-4r, 2), fill(4r, 2),
                           c, fill(-Inf, 2), zeros(2))
    (name = "tangent_circles", params = "r=$r,gamma=$gamma", build = build,
     starts = [[0.5r, 0.5r], [1.2r, 0.3r]],
     xstar = [r, 0.0], eq_rows = Int[],
     notes = "single-point feasible set; PL ratio ~ 8 x2^2 along x1=r")
end

# ---------------------------------------------------------------------------
# 4. water_network(a, p):
#    min h1
#    s.t. x1+x2 = 2a, x1+x3 = a, x2 = a,
#         x1^p = h1-h2, x2^p = h1-h3, x3^p = h2-h3,   x, h >= 0
#    Solution (a, a, 0, a^p, 0, 0), objective a^p. The bound x3 >= 0 is
#    active with a vanishing head-loss gradient (p > 1), and the equality
#    Jacobian plus active bounds admit no MFCQ direction.
# ---------------------------------------------------------------------------
function water_network(a::Float64, p::Float64)
    f(x) = x[4]                          # h1;  x = (x1,x2,x3,h1,h2,h3)
    c(x) = [x[1] + x[2] - 2a,
            x[1] + x[3] - a,
            x[2] - a,
            signed_pow(x[1], p) - (x[4] - x[5]),
            signed_pow(x[2], p) - (x[4] - x[6]),
            signed_pow(x[3], p) - (x[5] - x[6])]
    build(x0) = ADNLPModel(f, x0, zeros(6), fill(Inf, 6),
                           c, zeros(6), zeros(6))
    (name = "water_network", params = "a=$a,p=$p", build = build,
     starts = [fill(0.5, 6), [1.0, 1.0, 0.5, 1.5, 0.5, 0.5]],
     xstar = [a, a, 0.0, a^p, 0.0, 0.0], eq_rows = collect(1:6),
     notes = "x*=(a,a,0,a^p,0,0); head-loss written as sign(t)|t|^p")
end

# ---------------------------------------------------------------------------
# 5. redundant_equalities(m, alpha_pattern):
#    min a*x1 + 0.5*(x2-1)^2   s.t.  alpha_j*x1 = 0 (j=1..m),  box [-2,2]^2
#    All Jacobian rows are parallel: rank 1 for m rows, so LICQ/MFCQ fail
#    for m >= 2 and the multiplier set is an affine subspace of dim m-1.
# ---------------------------------------------------------------------------
function redundant_equalities(m::Int, alpha_pattern::Symbol; a::Float64 = 1.0)
    alpha = alpha_pattern === :ones ? ones(m) :
            alpha_pattern === :alt  ? [(-1.0)^(j + 1) for j in 1:m] :
            alpha_pattern === :geo  ? [2.0^(1 - j) for j in 1:m] :
            error("alpha_pattern must be :ones, :alt or :geo")
    f(x) = a * x[1] + 0.5 * (x[2] - 1.0)^2
    c(x) = [alpha[j] * x[1] for j in 1:m]
    build(x0) = ADNLPModel(f, x0, fill(-2.0, 2), fill(2.0, 2),
                           c, zeros(m), zeros(m))
    (name = "redundant_equalities", params = "m=$m,pattern=$alpha_pattern",
     build = build,
     starts = [[0.5, 0.0], [-1.0, 1.8]],
     xstar = [0.0, 1.0], eq_rows = collect(1:m),
     notes = "parallel equality rows; multiplier set = affine subspace")
end
