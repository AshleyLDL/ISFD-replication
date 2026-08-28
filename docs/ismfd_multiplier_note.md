# How ISMFD produces its multiplier estimates y and z

Self-contained technical note (2026-08-16). All formulas match the released
implementation (`src/solver.jl`, `src/subproblem.jl`) and the paper's
eq. (6)/(10); all numbers are regenerable from `scripts/waternet/certify.jl`.

## 1. Setting

Problem class: min f(x) + ψ0(x) s.t. c_I(x) ≤ 0, c_E(x) = 0, x ∈ X,
where X is a box (bound constraints) and ψ0 is a simple convex term
(often 0 or α‖x‖₁). ISMFD is a first-order infeasible method: at each
iterate it solves a convex quadratic subproblem (linearized constraints,
proximal quadratic term M/2‖d‖²) whose DUAL solution is a Fritz–John
(FJ) multiplier vector — an objective weight λ0 together with constraint
multipliers (λ_I, λ_E).

Key structural fact: the subproblem normalizes its duals on the simplex
λ0 + Σ_i λ_I,i = 1 with λ0, λ_I ≥ 0 (λ_E free). So the solver always has
a genuine FJ certificate, even when no KKT multiplier exists.

## 2. The normalization chain (how y arises)

Step 1 — raw subproblem duals: (λ0, λ_I, λ_E), with λ0 + Σλ_I = 1.

Step 2 — χ-normalization (paper eq. (6)): report
    λ̄ = λ / χ  with  χ = 1 + ‖λ_E‖₁ ,
so the reported normalized FJ multipliers (λ̄0, λ̄_I, λ̄_E) live in a
compact set. λ̄0 is the "objective weight" of the certificate:

    λ̄0 = λ0 / (1 + ‖λ_E‖₁),  and for a KKT-scaled vector y,
    λ̄0(y) = 1 / (1 + Σ y_I + ‖y_E‖₁).

Step 3 — KKT rescaling: whenever λ̄0 > 10⁻¹² the KKT multipliers are

    y_I = λ̄_I / λ̄0 ,   y_E = λ̄_E / λ̄0 .

χ cancels in this ratio, so y is invariant to the normalization
convention; only λ̄0 itself depends on χ.

The λ̄0-witness principle (proved; a 3-line compactness argument): if the
FJ residual → 0, feasibility → 0, and λ̄0 ≥ ε > 0 along a subsequence,
then the limit is a KKT point and ‖y‖∞ ≤ 1/ε. Conversely, if the KKT
multiplier set at the limit is EMPTY, λ̄0 → 0 is forced. So λ̄0 is a
built-in disclosure device: a healthy λ̄0 certifies bounded KKT
multipliers; a collapsing λ̄0 announces that only FJ (abnormal)
certificates exist.

Important honesty point: ISMFD does not explicitly minimize ‖y‖ or
"select" a multiplier. The subproblem's dual face at the terminal
iterate determines which FJ vector comes out. Empirically (103+
degenerate instances, ~1000 solves) the returned dual tracks the
bounded/minimum-norm branch of the multiplier set whenever a uniformly
conditioned certifying core exists along the trajectory (33/34 converged
certifiable cases; the one exception parked on a degenerate free dual
axis, disclosed by λ̄0 = 3×10⁻⁴). Why the subproblem dual dynamics select
the bounded branch is an OPEN question (supply side proved — a bounded
branch exists under uniform core stability; demand side conjectural).

## 3. The bound multipliers z (why they are recovered, not returned)

ISMFD handles the box X geometrically: the subproblem/prox step projects
onto X, so the bound constraints never appear as rows with explicit
multipliers. In KKT language the projection's optimality condition
contains the normal-cone term N_X(x) implicitly — the algorithm never
names a vector z.

For reporting R_stat = ‖∇f(w) + J(w)ᵀy − z‖∞ (bound-constrained
problems, e.g. the drinking-water network), z is therefore recovered a
posteriori by bound-dual elimination:

    r := ∇f(w) + J(w)ᵀ y ,      z := r₊  (componentwise positive part),
    R_stat := ‖r − z‖∞ = ‖min(r, 0)‖∞ .

Correctness of this recovery:
(a) EXACTNESS. z = r₊ is the exact minimizer of ‖r − z‖ over {z ≥ 0}
    (componentwise: if r_i ≥ 0 take z_i = r_i, error 0; if r_i < 0 the
    best feasible choice is z_i = 0, error |r_i|; r₊ attains both
    simultaneously, hence minimizes every monotone norm). So the
    reported R_stat is the SMALLEST stationarity residual any legal
    bound multiplier could achieve given (w, y) — a tight measure, not a
    generous one.
(b) COMPLEMENTARITY is not enforced by (a), so it is checked separately:
    max_i |w_i z_i| must be small (z may be positive only on active
    bounds). For ISMFD's waternet certificate: 4.5×10⁻⁸. Pass.
(c) FAIRNESS. Interior-point baselines (Ipopt) return explicit z, so
    their rows are graded with their OWN returned (y, z) — each method's
    row grades the certificate it returns. Cross-check: granting Ipopt
    the same recovery courtesy does not rescue it on the degenerate
    water-network problem: its no-bound-relaxation run improves only
    from R_stat 1.7×10¹⁰ to 2.2×10⁸, with the recovered z violating
    complementarity at magnitude 1.3×10⁸; its default run's stationarity
    would drop to 0 but its own returned certificate is inconsistent at
    magnitude 28, complementarity is 5.8×10⁻⁵, its exit status is a
    numerical error, and its primal point is 10⁻⁴ from the optimum.

## 4. Worked example (drinking-water network, MFCQ fails, multiplier set unbounded)

Problem: min h1 over x, h ≥ 0 with six equality constraints (three flow
balance, three friction x_i^1.8 = head differences). At the unique
global minimizer the KKT multiplier set is nonempty but UNBOUNDED (a
ray), so by Gauvin's theorem MFCQ fails: any solver must land somewhere
on that ray.

ISMFD terminal certificate (identical to all displayed digits on Linux
x86-64 and macOS-ARM):
  iterations 3; λ̄0 = 0.365273 (healthy);
  y = λ̄_E/λ̄0 with ‖y‖∞ = 0.585241 — essentially the minimum-norm point
  of the multiplier ray;
  z = (∇f + Jᵀy)₊; R_stat = 4.6×10⁻¹¹; complementarity 4.5×10⁻⁸;
  |h1 − h1*| = 3.0×10⁻¹¹.

Ipopt on the same problem (its own returned y, z; Linux values):
  no bound relaxation: ‖y‖∞ = 3.0×10¹⁴, R_stat = 1.7×10¹⁰,
  "feasible point found" abort after 6 iterations;
  default: ‖y‖∞ = 1.2×10⁴, R_stat = 28, numerical-error exit.
  Its terminal state is floating-point-environment sensitive (on macOS
  the no-relax run instead converges quietly to duals ~1.2×10⁴ — a
  different point of the same unbounded set). ISMFD's certificate is
  platform-invariant here.

Interpretation: the unbounded multiplier set gives an interior-point
method no anchor — where it stops on the ray is uncontrolled (1e4 or
1e14, machine-dependent). ISMFD's λ̄0-normalized dual face lands at the
bounded branch reproducibly, and its λ̄0 value simultaneously certifies
the multiplier's size (‖y‖ ≤ 1/λ̄0 up to the simplex bookkeeping).

## 5. Questions a critical reader might ask (and the answers we have)

Q: Does ISMFD ever fake a certificate when no KKT point exists?
A: No — λ̄0 → 0 is logically forced there (witness corollary), and in
   ~100 degenerate instances it always collapsed honestly, while Ipopt
   returned "success" with large or even deceptively moderate
   multipliers at KKT-empty points.

Q: Is z = r₊ a courtesy that inflates ISMFD's quality?
A: No — it is the tightest legal choice (proof above), it is validated
   by the separate complementarity check, and applying the same
   courtesy to the baseline does not change any qualitative conclusion.

Q: Is the bounded-branch selection guaranteed?
A: Not yet — it is an empirical regularity (33/34) plus a proved
   existence result (bounded branch exists under uniform core
   stability along the trajectory). The selection theorem is open; one
   counterexample class is known where any trajectory method is forced
   into multiplier growth at a provable rate (which ISMFD attains
   optimally, disclosed by its falling λ̄0).
