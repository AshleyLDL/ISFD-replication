# Paper ↔ code mapping

Quick reference for reviewers relating the paper's notation to this
implementation. All file references are relative to the repository root.

## Notation

The code uses the paper's symbols directly.

| Paper | Code | Meaning |
|---|---|---|
| c_I(x) ≤ 0 | `cI_vals` | inequality constraints |
| c_E(x) = 0 | `cE_vals` | equality constraints |
| J_I(x) | `JI` | Jacobian of c_I |
| J_E(x) | `JE` | Jacobian of c_E |
| ℓ ≤ x ≤ u | `lvar`, `uvar` | variable bounds |
| F = f + ψ₀ | `F_value`, `psi0` | objective plus the prox-friendly term |
| (λ₀, λ_I, λ_E) | `λ0`, `λI`, `λE` | Fritz–John multipliers of the Step-1 subproblem |
| (λ̄₀, λ̄_I, λ̄_E) | `lambda0_bar`, `lambdaI_bar`, `lambdaE_bar` | the same, normalized by χ = 1 + ‖λ_E‖ (history fields) |
| y_I = λ_I/λ₀, y_E = λ_E/λ₀ | `yI`, `yE` | KKT multipliers, formed wherever a KKT quantity is computed or reported |
| c⁺(x) | `tau_func`, `restoration_residual` | the violation vector of Step 3. The code stacks it as τ(x) = [c_I; c_E; −c_E] so that a single positive part covers both constraint types: ‖τ(x)₊‖ = ‖c⁺(x)‖, and the restoration merit υ(x) = ½‖c⁺(x)‖² is ½‖τ(x)₊‖². τ is an implementation device, not paper notation. |
| c(x) = [c_I₊(x); c_E(x)] | `feasibility_vector` | the stacked feasibility vector of the acceptance tests |

Note that `tau_func` in `src/restoration.jl` receives the *stacked* vector τ,
not the inequality block alone. Writing an equality as the pair c_E, −c_E lets
one positive part express both constraint types at once, so the three
feasibility-reduction solvers all minimize the same quantity,

    ½‖τ(x)₊‖² = ½(‖c_I₊(x)‖² + ‖c_E(x)‖²) = ½‖c⁺(x)‖² = υ(x),

the squared violation of the paper. Reading `tau_func` as "the inequality
constraints" would therefore be wrong.

## Solver constructor (`ISMFDSolver`, `src/solver.jl`)

| Paper symbol | Constructor keyword | Paper role |
|---|---|---|
| M̲ | `M_lower` | lower bound of the regularization weight |
| β | `β` | feasibility-reduction trigger factor (restoration is invoked when infeasibility ≤ β·r would fail; see the acceptance tests) |
| θ | `θ` | restoration sufficient-reduction factor |
| κ | `κ` | line-search / step-acceptance constant |
| ε (ε_feas, ε_stat) | `ε` or `eps_feas`/`eps_stat` | stopping tolerances |
| — | `termination` | `:fj` normalized Fritz–John residual, `:kkt` KKT residual, `:both` |
| — | `second_order` | `false` = first-order main step, `true` = second-order main step (Approach B) |
| — | `reselect_multipliers` | opt-in, reporting-only: re-pick the dual certificate as the max-λ̄₀ point of the subproblem's dual optimal face (used by the drinking-water λ₀ sweep; the trajectory is bit-for-bit unchanged) |

## Update rule of M (trust-region-ratio warm start)

Implemented in `src/solver.jl`:

* Per-iteration initialization: `M = max(M_lower, M_prev)`.
* After an accepted step, the ratio `ρ_k = (F(x̃ᵏ) − F(x^{k+1})) / pred_k`
  with `pred_k = −(∇f(x̃ᵏ)ᵀ d_eff + ψ₀(x^{k+1}) − ψ₀(x̃ᵏ))` (guarded by
  `pred > 1e-14`) sets the carry:
  * `ρ < 0.1` → `M_prev = 2·M_k` (grow),
  * `ρ ≥ 0.9` and no restoration this iteration → `M_prev = max(M_lower, M_k/2)` (shrink),
  * otherwise `M_prev = M_k` (keep).

Constants `TR_ETA_LOW = 0.1`, `TR_ETA_HIGH = 0.9`, `TR_GROW = 2.0`,
`TR_SHRINK = 0.5` at the top of `src/solver.jl`.

## Objective rescaling on the CUTEst set

`scripts/cutest/run_cutest.jl` hands the solver a `ScaledNLPModel`, which
multiplies the objective — and nothing else — by

    s = min(1, 100 / ||grad f(x0)||_inf),

Ipopt's `nlp_scaling_method = gradient-based` with
`nlp_scaling_max_gradient = 100`. Rescaling the objective by a positive
constant leaves the feasible set, the solution set and the KKT system
unchanged, so the method is applied to a problem of the same class; what it
buys is a model subproblem in which objective decrease and constraint
violation are on comparable scales.

The certificate is **not** computed on that model. `compute_kkt_residual`
divides the constant back out (`obj_scale`), so a reported residual — and the
1e-4 tolerance it is compared against — always refers to the problem as given:

    Fritz-John weight on f is lambda0 * s,  hence  y = lambda / (lambda0 * s),
    and f enters the residual with weight 1/s, cancelling the s in grad.

Without this the tolerance would silently be relaxed by 1/s, which on the
worst problem of the set (EQC, ||grad f(x0)|| ~ 7e11) would mean certifying a
point whose true residual is of order 1e5. Objective values are likewise
divided back out before being written to `results/cutest/`.

The other three experiments never rescale: they pass the problem as given.

## Stationarity certificates

The stationarity term of both residuals is the fixed-point residual of a
unit-step proximal-gradient step,
`R(x, λ) = ‖x − prox_{ψ₀+δ_X}(x − ∇_x L(x, λ))‖`,
normalized as described in the paper (Fritz–John: multipliers on the simplex;
KKT: objective multiplier 1). `history` rows expose `kkt_residual`, `r_fj`,
`lambda0_bar`, `lambdaI_bar`, and `infeas_trial`; certificates are evaluated
at the trial point of the accepted step.

## Feasibility-reduction mechanisms (`restoration_solver`)

| Paper name | Type |
|---|---|
| proximal gradient (PG) | `ProximalGradientSolver` |
| regularized Gauss–Newton (GN) | `GaussNewtonSolver` |
| prox-linear (PL) | `ProxLinearSolver` |

## Experiments

| Paper section | Driver | What is compared |
|---|---|---|
| CUTEst benchmark | `scripts/cutest/` | the six variants of the method itself, {PG, GN, PL} × {first-order, second-order main step}, on 344 problems |
| QCQP | `scripts/qcqp/` | ISMFD against LCPG [Boob2024] on the QCQP instances of that paper |
| Drinking-water network | `scripts/waternet/` | ISMFD against Ipopt on the degenerate instance of [HaeserHinderYe2021] |
| Fritz–John examples | `scripts/bqw/` | ISMFD against Ipopt and against Algorithm 1 of [Birge2000], on that paper's Examples 1.1 and 1.2 |

### LCPG as implemented here

`lcpg_clarabel` in `scripts/qcqp/qcqp_lib.jl` is a port of the authors'
reference implementation, and the choices that affect its progress are theirs,
not ours:

* stepsize constants `L_i` from their own routine (ARPACK, `tol = 1e-3`, no
  inflation), for the objective as well as every constraint;
* level initialization `η⁰_i = 10⁻³ c_i(x⁰)` and the summable schedule
  `δ_{k,i} = −η⁰_i/((k+1)(k+2))`, i.e. `η^k_i = η⁰_i/(k+1) → 0`.

What we changed, so that the comparison is like for like: both methods stop on
the same fixed-point KKT residual at 1e-4 rather than on LCPG's native
relative-change test, both solve their subproblems with Clarabel at the same
1e-10 tolerance, and both are warmed up before the timed run. See
`results/README.md`.

## References for the reproduced test problems

Full entries in `docs/references.bib`.

* **[HaeserHinderYe2021]** G. Haeser, O. Hinder, Y. Ye, *On the behavior of
  Lagrange multipliers in convex and nonconvex infeasible interior point
  methods*, Mathematical Programming 186 (2021) 257–288. Source of the
  drinking-water network of `scripts/waternet/`. We reproduce the instance
  from the authors' code rather than the constants printed in the paper (see
  the header of `scripts/waternet/waternet.jl`).
* **[Birge2000]** J. R. Birge, L. Qi, Z. Wei, *A variant of the
  Topkis–Veinott method for solving inequality constrained optimization
  problems*, Applied Mathematics and Optimization 41 (2000) 309–330. Source of
  the two Fritz–John examples of `scripts/bqw/` and of the reference algorithm
  they are compared against.
* **[Boob2024]** D. Boob, Q. Deng, G. Lan, *Level constrained first order
  methods for function constrained optimization*, Mathematical Programming.
  Source of the QCQP instances (Section 8.1) and of the LCPG method the QCQP
  experiment compares against; `scripts/qcqp/qcqp_lib.jl` ports their reference
  implementation.
* The benchmark set is CUTEst (Gould, Orban and Toint, Computational
  Optimization and Applications 60 (2015) 545–557); the 344 selected problems
  are listed in `data/tasks_cutest_344.txt` with their dimensions in
  `data/cutest_problems.csv`.
