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
| τ(x) = [c_I; c_E; −c_E] | `tau_func`, `restoration_residual` | the restoration residual, whose positive part drives Step 3 |
| c(x) = [c_I₊(x); c_E(x)] | `feasibility_vector` | the stacked feasibility vector of the acceptance tests |

Note that `tau_func` in `src/restoration.jl` is the *stacked* residual τ, not the
inequality block alone: the feasibility-reduction solvers minimize
½‖τ(x)₊‖², which equals ½(‖c_I₊(x)‖² + ‖c_E(x)‖²).

## Solver constructor (`ISMFDSolver`, `src/solver.jl`)

| Paper symbol | Constructor keyword | Paper role |
|---|---|---|
| M̲ | `M_lower` | lower bound of the regularization weight |
| β | `β` | feasibility-reduction trigger factor (restoration is invoked when infeasibility ≤ β·r would fail; see the acceptance tests) |
| θ | `θ` | restoration sufficient-reduction factor |
| κ | `κ` | line-search / step-acceptance constant |
| ε (ε_feas, ε_stat) | `ε` or `eps_feas`/`eps_stat` | stopping tolerances |
| — | `termination` | `:fj` normalized Fritz–John residual, `:kkt` KKT residual, `:both` |
| — | `second_order` | `false` = scalar main step, `true` = curvature-enhanced (Approach B) |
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

| Paper section | Driver | Notes |
|---|---|---|
| CUTEst benchmark | `scripts/cutest/` | 344 problems × {PG,GN,PL} × {scalar, curvature-enhanced} |
| QCQP vs LCPG | `scripts/qcqp/` | LCPG implemented in `scripts/qcqp/qcqp_lib.jl` (`lcpg_clarabel`): `L_i = |λ_max(Q_i)|` (exact for n ≤ 1200, power iteration ×1.05 above), `η⁰_i = 10⁻³·c_i(x⁰)`, `δ_{k,i} = −η⁰_i/((k+1)(k+2))` ⟺ `η^k = η⁰/(k+1)` |
| Drinking-water network | `scripts/waternet/` | Haeser–Hinder–Ye degenerate instance; multiplier boundedness |
| Birge–Qi–Wei FJ examples | `scripts/bqw/` | BQW Algorithm 1 implemented in `scripts/bqw/bqw.jl` |
