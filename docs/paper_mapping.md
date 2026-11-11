# Paper ↔ code mapping

Quick reference for reviewers relating the paper's notation to this
implementation. All file references are relative to the repository root.

## Notation

The code uses the paper's symbols directly.

| Paper | Code | Meaning |
|---|---|---|
| $c_{\mathcal I}(x) \le 0$ | `cI_vals` | inequality constraints |
| $c_{\mathcal E}(x) = 0$ | `cE_vals` | equality constraints |
| $\nabla c_{\mathcal I}(x)$ | `JI'` | the paper stacks gradients as columns, the code stores the m×n Jacobian `JI` (row $i$ = $`\nabla c_i(x)^\top`$) — so the paper's $`\nabla c_{\mathcal I}(x)^\top d`$ is `JI * d` in code |
| $\nabla c_{\mathcal E}(x)$ | `JE'` | same convention: $`\nabla c_{\mathcal E}(x)^\top d`$ is `JE * d` |
| $\ell \le x \le u$ | `lvar`, `uvar` | variable bounds |
| $F = f + \psi_0$ | `F_value`, `psi0` | composite objective: smooth $f$ plus the simple convex term $\psi_0$ |
| $(\lambda_0, \lambda_{\mathcal I}, \lambda_{\mathcal E})$ | `λ0`, `λI`, `λE` | Fritz–John multipliers of the Step-1 subproblem |
| $`(\overline{\lambda}_0, \overline{\lambda}_{\mathcal I}, \overline{\lambda}_{\mathcal E})`$ | `lambda0_bar`, `lambdaI_bar`, `lambdaE_bar` | the same, normalized by $\kappa = 1 + \Vert\lambda_{\mathcal E}\Vert_1$ (history fields) |
| $`\widehat\lambda_{\mathcal I} = \lambda_{\mathcal I}/\lambda_0`$, $`\widehat\lambda_{\mathcal E} = \lambda_{\mathcal E}/\lambda_0`$ | `yI`, `yE` | KKT-scaled multipliers, formed wherever a KKT quantity is computed or reported |
| $c^+(x)$ | `tau_func`, `reduction_residual` | the violation vector of Step 3. The code stacks it as $`\tau(x) = [c_{\mathcal I}\,;\; c_{\mathcal E}\,;\; -c_{\mathcal E}]`$ so that a single positive part covers both constraint types: $`\Vert(\tau(x))_+\Vert = \Vert c^+(x)\Vert`$, and the reduction merit $`\upsilon(x) = \tfrac12\Vert c^+(x)\Vert^2`$ is $`\tfrac12\Vert(\tau(x))_+\Vert^2`$. $\tau$ is an implementation device, not paper notation. |
| $`c(x) = [(c_{\mathcal I}(x))_+ \,;\; c_{\mathcal E}(x)]`$ | `feasibility_vector` | the stacked feasibility vector of the acceptance tests |

Note that `tau_func` in `src/reduction.jl` receives the *stacked* vector
$\tau$, not the inequality block alone. Writing an equality as the pair
$c_{\mathcal E}, -c_{\mathcal E}$ lets one positive part express both
constraint types at once, so the three feasibility-reduction solvers all
minimize the same quantity,

$$\tfrac12\Vert(\tau(x))_+\Vert^2 = \tfrac12\bigl(\Vert (c_{\mathcal I}(x))_+\Vert^2 + \Vert c_{\mathcal E}(x)\Vert^2\bigr) = \tfrac12\Vert c^+(x)\Vert^2 = \upsilon(x),$$

the squared violation of the paper. The identity holds row-wise because
for any scalar $e$

$$(e)_+^2 + (-e)_+^2 = e^2,$$

so each equality contributes through whichever of the pair
$`c_{\mathcal E}, -c_{\mathcal E}`$ is currently violated, and the sum of
the two squared positive parts reconstructs $`c_{\mathcal E}^2`$ exactly.
Concretely, `tau_func` is the closure `x -> reduction_residual(nlp, x)`
that the solver passes to `solve_reduction`, and `tau_jac` returns the
stacked Jacobian $`[J_{\mathcal I}; J_{\mathcal E}; -J_{\mathcal E}]`$.

## Solver constructor (`ISFDSolver`, `src/solver.jl`)

| Paper symbol | Constructor keyword | Paper role |
|---|---|---|
| $\underline{M}$ | `M_lower` | lower bound of the regularization weight |
| $\beta$ | `β` | feasibility-reduction trigger factor (reduction is invoked when infeasibility $\le \beta r$ would fail, see the acceptance tests) |
| $\theta$ | `θ` | reduction step-size cap factor |
| $\varepsilon$ ($\varepsilon_{\mathrm{feas}}, \varepsilon_{\mathrm{stat}}$) | `ε` or `eps_feas`/`eps_stat` | stopping tolerances |
| — | `termination` | `:fj` normalized Fritz–John residual, `:kkt` KKT residual, `:both` |
| — | `second_order` | `false` = scalar-regularized formulation, `true` = curvature-enhanced variant (second-order subproblem and the matching descent and equality acceptance tests) |
| — | `stop_callback` | opt-in: a function of the iteration state that replaces the stopping test selected by `termination`. `nothing` (default) keeps that test. Used only by the QCQP examples, see `scripts/qcqp/README.md` |

Every unicode keyword has an ASCII alias: `beta`, `theta`, `tau`,
`gamma_tau`, `epsilon`. If both spellings are passed, the ASCII name
wins.

## Update rule of M

Implemented in `src/solver.jl`:

* Per-iteration initialization: `M = max(M_lower, M_prev)`.
* After an accepted step, the ratio
  $`\rho_k = \bigl(F(\tilde x^k) - F(x^{k+1})\bigr)/\mathrm{pred}_k`$ with
  $`\mathrm{pred}_k = -\bigl(\nabla f(\tilde x^k)^\top d + \psi_0(x^{k+1}) - \psi_0(\tilde x^k)\bigr)`$
  (guarded by $\mathrm{pred}_k > 10^{-14}$) sets the carry:
  * $\rho_k < 0.1$: `M_prev = 2*M_k` (grow),
  * $\rho_k \ge 0.9$ and no reduction this iteration: `M_prev = max(M_lower, M_k/2)` (shrink),
  * otherwise `M_prev = M_k` (keep).

Constants `TR_ETA_LOW = 0.1`, `TR_ETA_HIGH = 0.9`, `TR_GROW = 2.0`,
`TR_SHRINK = 0.5` at the top of `src/solver.jl`.

## Floating-point tolerances in the acceptance tests

The three acceptance tests of the main step are checked with small
tolerances that absorb rounding error in the subproblem solves
(`find_M_and_solve_subproblem!` in `src/solver.jl`). No driver changes the
first two.

* Descent and equality tests: `slack_abs = 1e-6` is added to the right-hand
  side (`slack_rel = 0`).
* Descent test: it also counts as passed when
  $0 < |F(x^{k+1}) - F(\tilde x^k)| < 10^{-12}\,(|F(x^{k+1})| + |F(\tilde x^k)|)$.
* Feasibility test: `feas_slack` is added to the right-hand side, `0` in the
  CUTEst drivers and the default `1e-7` in the QCQP and drinking-water
  drivers. Once `M > 1e8` the test uses `1e-6` instead, in every experiment.

The same tolerances apply to the curvature-enhanced variant.

## Step-1 regularization search when it does not accept

The doubling search of Step 1 is capped at 20 trials (the `for _ in 1:20`
loop in `find_M_and_solve_subproblem!`, `src/solver.jl`). The analysis needs
no cap, since some finite M is acceptable, but the implementation solves each
trial subproblem in finite precision and needs a definite exit.

If no trial is accepted, the routine returns the candidate of its last trial
together with the flag `"warn"` in place of a status message, and reports
$`M = 2^{20} M_{k,0}`$, one doubling beyond that trial (no driver sets
`M_upper`, which would cap this value). `solve!` then sets the next
warm start from this M by the usual carry rule, with the ratio of the most
recent accepted step. The clamped warm start that the routine stores before
returning is overwritten there.

The flagged candidate is treated as follows. It is stop-tested like any
other trial point: if it satisfies the feasibility and residual tolerances,
the run stops successfully there. If it does not, the flag suppresses
acceptance without reduction (`msg != "warn"` in the Step-3 test of
`solve!`), so the point is routed through the feasibility reduction whatever
its Fritz John residual would otherwise allow.

So a run that never enters the reduction took this path at most once, at its
last iteration.

## No objective rescaling

Every problem, in every experiment, is passed to the solver exactly as given:
the CUTEst driver hands the solver the raw `CUTEstModel`, and the reported
KKT residual, feasibility and objective values all refer to that problem.

(`src/scaled_nlp.jl` keeps an opt-in Ipopt-style rescaling wrapper, driver
env `ISFD_GMAX`, for experimentation only. No reported run uses it, and the
guard in `compute_kkt_residual` converts any opted-in run's residual back to
the problem as given.)

## Stopping criteria

The solver reports two stationarity residuals, `r_fj` and `kkt_residual`.
Both are the paper's proximal residual

$$r_{\mathrm{prox}}(x, \lambda_0, \lambda) = \max\lbrace \Vert x - \mathrm{prox}_{\lambda_0\psi_0 + \delta_X}(x - g(x, \lambda_0, \lambda))\Vert_2, \quad \sum_{i \in \mathcal I} \lambda_i \lvert c_i(x)\rvert \rbrace,$$

where $\lambda = (\lambda_{\mathcal I}, \lambda_{\mathcal E})$ collects the
inequality and equality multipliers,
$g(x, \lambda_0, \lambda) = \lambda_0 \nabla f(x) + \sum_i \lambda_i \nabla c_i(x)$
with the sum over all constraints, and $\delta_X$ is the indicator function
of the box constraints. The two residuals differ in the multipliers they
are evaluated at:

* `r_fj` — the Fritz John proximal residual
  $r_{\mathrm{prox}}(x, \overline\lambda_0, \overline\lambda)$ at the normalized multipliers.
* `kkt_residual` — the KKT proximal residual $r_{\mathrm{prox}}(x, 1, \widehat\lambda)$: objective weight $1$ and the
  KKT-scaled multipliers $\widehat\lambda_{\mathcal I} = \lambda_{\mathcal I}/\lambda_0$,
  $\widehat\lambda_{\mathcal E} = \lambda_{\mathcal E}/\lambda_0$.

`history` rows expose `kkt_residual`, `r_fj`, `lambda0_bar`, `lambdaI_bar`,
and `infeas_trial`. Residuals are evaluated at the trial point of the
accepted step.

## Feasibility-reduction mechanisms (`reduction_solver`)

| Paper name | Type |
|---|---|
| proximal gradient (PG) | `ProximalGradientSolver` |
| regularized Gauss–Newton (GN) | `GaussNewtonSolver` |
| prox-linear (ProxLin, `PL` in file and directory names) | `ProxLinearSolver` |

### The ProxLin reduction, exactly as implemented

ProxLin is an experimental numerical reduction. It is included in the
benchmark comparison and is not covered by the PG/GN complexity result.
The rules below are the active implementation
(`ProxLinearSolver` and its `solve_reduction` method in
`src/reduction.jl`). One reduction call performs a single backtracking
search and returns after the first accepted trial.

**Trial model.** For the reduction input $y^0$ and regularization
parameter $\alpha$, with $X$ the box $\ell \le y \le u$:

$$y^{+}(y^0, \alpha) \in \arg\min_{y \in X} \lbrace \Vert c^+(y^0; y)\Vert_2 + \tfrac{\alpha}{2}\Vert y - y^0\Vert_2^2 \rbrace,$$

where $c^+(y^0; y)$ is the violation of the constraints linearized at
$y^0$, evaluated at $y$.

**Acceptance tests.** A trial $y^+$ is accepted when both

$$\Vert y^+ - y^0\Vert_2 \le \theta \Vert c^+(y^0)\Vert_2 \qquad \text{and} \qquad \Vert c^+(y^+)\Vert_2 \le \Vert c^+(y^0)\Vert_2 - \tfrac{\sigma\alpha}{2}\Vert y^+ - y^0\Vert_2^2$$

hold. The displacement test (left) has the same form used by the PG and
GN reductions. The sufficient-decrease test (right) is where ProxLin
differs: it bounds the *unsquared* violation norm
$\Vert c^+ \Vert_2$, whereas PG and GN enforce decrease of the
squared-violation function $v(x) = \tfrac12 \Vert c^+(x)\Vert_2^2$.

**Backtracking rule.** The implementation values are
$\alpha_0 = 10^{-3}$, $q = 2$, and $\sigma = 0.5$. If either
acceptance test fails, the weight is increased to $q\alpha$ and the
trial subproblem is re-solved.

**Implementation safeguards.**

* At most 100 backtracking trials per reduction call.
* If no trial is accepted, $y^0$ is returned unchanged and the outer
  iteration continues.
* The trial problem is modeled with Convex.jl and solved with Clarabel.
  No solver options are set on this path, so the pinned Clarabel v0.7.1
  defaults apply: `tol_gap_abs = tol_gap_rel = 1e-8`, `tol_feas = 1e-8`
  (one setting bounding both scaled residuals), and at most 200
  interior-point iterations. This differs from the Step-1 subproblem,
  which sets its gap tolerances to `1e-10` explicitly.

**Equality handling.** Internally the violation is evaluated through the
stacked residual $`\tau(x) = [c_{\mathcal I}\,;\; c_{\mathcal E}\,;\; -c_{\mathcal E}]`$
with a single positive part, so that
$`\Vert(\tau(x))_+\Vert_2 = \Vert c^+(x)\Vert_2`$ (see the $\tau$ row
in the Notation section above). This stacking is an implementation
device for building the Convex.jl model. The paper's definition of
$c^+$ is unchanged.

## Experiments

| Paper section | Driver | What is compared |
|---|---|---|
| CUTEst benchmark | `scripts/cutest/` | the six variants of the method itself, {PG, GN, ProxLin} × {scalar-regularized formulation, curvature-enhanced variant}, on 344 problems |
| QCQP | `scripts/qcqp/` | ISFD against LCPG [Boob2025] on the QCQP instances of that paper |
| Drinking-water network | `scripts/waternet/` | ISFD against Ipopt on the degenerate instance of [HaeserHinderYe2021] |

### LCPG as implemented here

`lcpg_clarabel` in `scripts/qcqp/qcqp_lib.jl` is a Julia translation of
the Python reference implementation of [Boob2025] and keeps its
algorithmic choices:

* stepsize constants `L_i` from their own routine (ARPACK, `tol = 1e-3`, no
  inflation), for the objective as well as every constraint,
* level initialization `η⁰_i = 10⁻³ c_i(x⁰)` and the summable schedule
  `δ_{k,i} = −η⁰_i/((k+1)(k+2))`, i.e. `η^k_i = η⁰_i/(k+1) → 0`.

Comparison setup: `scripts/qcqp/README.md`.

## References for the reproduced test problems

Full entries in `docs/references.bib`.

* **[HaeserHinderYe2021]** G. Haeser, O. Hinder, Y. Ye, *On the behavior of
  Lagrange multipliers in convex and nonconvex infeasible interior point
  methods*, Mathematical Programming 186 (2021) 257–288. Source of the
  drinking-water network of `scripts/waternet/`. We reproduce the instance
  from the authors' code rather than the constants printed in the paper (see
  the header of `scripts/waternet/waternet.jl`).
* **[Boob2025]** D. Boob, Q. Deng, G. Lan, *Level constrained first order
  methods for function constrained optimization*, Mathematical Programming
  209 (2025) 1--61.
  Source of the QCQP instances (Section 8.1) and of the LCPG method the QCQP
  experiment compares against.
* **[GouldOrbanToint2015]** N. I. M. Gould, D. Orban, Ph. L. Toint, *CUTEst:
  a constrained and unconstrained testing environment with safe threads for
  mathematical optimization*, Computational Optimization and Applications 60
  (2015) 545–557. The benchmark collection. The 344 selected problems are
  listed in `data/tasks_cutest_344.txt` with their dimensions in
  `data/cutest_problems.csv`.
