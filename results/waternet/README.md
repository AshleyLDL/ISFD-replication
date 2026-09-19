# Drinking-water network results: how to read these files

## `certify.log` — the paper's table

Every cell of the paper's water-network table, from single uncapped solves:
ISMFD (3 iterations, stopping criterion met, fixed-point residual
1.6e-7) and two Ipopt runs, each row including the original-problem
constraint violation ||c+(w)||_2 at the returned point. **The Ipopt iteration counts are failure
points, not convergence**: `Feasible_Point_Found` after 6 iterations
(`bound_relax_factor = 0`) and `Error_In_Step_Computation` after 27
(default options) are abort statuses — at the returned points the shared
fixed-point residual is 2.2e+8 and 3.1e-4, far from the 1e-6 tolerance.

The extra ISMFD lines are an independent check against the analytic
optimum: the problem is small enough to solve by hand ($`h_1^\ast = 0.5^{1.8}`$),
and the log verifies the returned point against the hand-derived
optimality system (the equations in the parenthesis) to about 1e-11.
In these lines `y` is the vector of constraint multipliers (the paper's
KKT-scaled equality multipliers; Ipopt's `mult_g`) and `z` is the vector
of bound multipliers for the constraints $x \ge 0$, reconstructed
componentwise as $`z = \max\lbrace \nabla f + s J^\top y, 0\rbrace`$ under
the better of the two sign conventions $s \in \lbrace +1, -1 \rbrace$.
Regenerate with `julia --project=scripts scripts/waternet/certify.jl`.

## Ipopt run labels

The two Ipopt variants appear under these names:

| in these files | in the paper | Ipopt option |
|---|---|---|
| `Ipopt w/o perturb` | IPOPT (no bound relax.) | `bound_relax_factor = 0` (bounds enforced exactly) |
| `Ipopt w/ perturb` | IPOPT (default) | Ipopt defaults (`bound_relax_factor = 1e-8`, bounds internally relaxed) |

The "perturb" wording follows the code of [HaeserHinderYe2021].

## `dual_trajectories.csv` — dual norms along the way

Column `lambda_hat_E_inf` is the equality-multiplier norm at each recorded
step. The two solver types are recorded differently:

* **ISMFD rows**: the per-iteration history of one run — it stops at
  iteration 3 with the norm at 0.585.
* **Ipopt rows**: Ipopt does not expose per-iteration multipliers, so row
  `iter = k` is a *separate fresh solve capped at* `max_iter = k`, for
  k = 0, ..., 60 (the extraction method of [HaeserHinderYe2021], grid chosen to
  match their figure). `iter` is therefore the cap, not a termination
  count. Once k passes the run's natural failure point (6 and 27), every
  capped solve dies at the same place and returns the same point — the
  curve is flat from there on.

The wild swings across adjacent caps in the `Ipopt w/o perturb` rows
(0 → 1.8e4 → 4.8e8 → 3.0e14 → 3.0e14 → 0 → 44.8 → 3.0e14) are the
finding, not noise: the multiplier set is unbounded, and where a capped
interior-point run lands on it is uncontrolled. ISMFD's three rows climb
monotonically to the bounded value 0.585.

## `summary.csv` — roll-up of the trajectory run

Per solver: `iterations` counts the recorded points of the trajectory grid
above (61 for the Ipopt arms — not their own termination counts, which are
in `certify.log`), and `max_dual` is the maximum of `lambda_hat_E_inf`
over the last 20% of recorded points.

## `lambda0_sweep.csv` — ISMFD from 56 different starting points

The same problem and the same solver configuration, re-run from 56
different initial points x⁰ (50 random, 6 structured), each with the
reselection flag off and on — showing the paper's one-run results do not
depend on the starting point. Column legend: `results/README.md`,
waternet section.

These files are written by `scripts/waternet/run_all.jl`, `certify.jl`,
`lambda0_sweep.jl`, and `reduction_comparison.jl`.

## `reduction_comparison.csv` — does the result depend on the reduction routine?

The reported table uses the ProxLin reduction. This file runs the same
configuration with all three routines, at both feasibility tolerances,
produced by `scripts/waternet/reduction_comparison.jl`.

| reduction | ε_feas | status | iters | ‖λ̂_E‖∞ | ‖c⁺(w)‖₂ | r_fp |
|---|---|---|---|---|---|---|
| ProxLin | 1e-6 | stopping criterion met | 3 | 5.9e-1 | 1.8e-10 | 1.6e-7 |
| PG | 1e-6 | stopping criterion met | 58 | 6.2e-1 | 7.5e-7 | 9.7e-7 |
| GN | 1e-6 | iteration limit | 5000 | 6.2e-1 | 5.9e-6 | 6.6e-8 |

All three return equality multipliers of order one, against Ipopt's 1.2e4
and 3.0e14, so the bounded-multiplier conclusion does not depend on which
routine is used. The `lambda0_bar` column shows the Fritz-John weight stays
away from zero in every case (0.365 for ProxLin, 0.331 for PG and GN).

**The GN row is a point at the iteration cap, not a returned solution.** It
satisfies the stationarity half of the stopping test with room to spare and
misses the feasibility half by a factor of about six. The reduction returns a
zero step there, so the iterate stops changing at iteration 4 and the
remaining iterations make no progress: at ε_feas = 1e-5 the same run
terminates at iteration 5 at the same point to six significant figures.

