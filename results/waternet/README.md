# Drinking-water network results: how to read these files

## `certify.log` — the ProxLin and Ipopt rows of the paper's table

The ISFD ProxLin row and the two Ipopt rows of the paper's water-network
table, from single uncapped solves. The ISFD PG and GN rows are the
ε_feas = 1e-5 rows of `reduction_comparison.csv` (below). The log holds
ISFD (3 iterations, stopping criterion met, KKT proximal residual
1.6e-7) and two Ipopt runs, each row including the original-problem
constraint violation ||c+(w)||_2 at the returned point. Both solvers use
ε_stat = 10⁻⁴ and ε_feas = 10⁻⁵ (Ipopt: `tol = 1e-4`, `constr_viol_tol = 1e-5`).

**The two Ipopt statuses need reading.** With `bound_relax_factor = 0`
Ipopt aborts with `Feasible_Point_Found` after 6 iterations, at a point
where the shared KKT proximal residual is 2.2e+8. With default options it
reports `Solve_Succeeded` after 19 iterations, at a point whose equality
multipliers have norm 5.0e11 and whose shared KKT proximal residual is
0.29. That status is correct on Ipopt's own terms: its termination test
divides the dual infeasibility by a factor that grows with the multiplier
norm (Wächter and Biegler 2006, Section 2.1, the scaling s_d), so a
multiplier of order 10^11 lets the scaled test pass at a point that is not
stationary in the unscaled sense. The primal point is feasible to 3.8e-10
and within 1.2e-4 of the optimal objective. What the status says nothing
about is the multiplier estimate.

The extra ISFD lines are an independent check against the analytic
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

* **ISFD rows**: the per-iteration history of one run — it stops at
  iteration 3 with the norm at 0.585.
* **Ipopt rows**: Ipopt does not expose per-iteration multipliers, so row
  `iter = k` is a *separate fresh solve capped at* `max_iter = k`, for
  k = 0, ..., 60 (the extraction method of [HaeserHinderYe2021], grid chosen to
  match their figure). `iter` is therefore the cap, not a termination
  count. Once k passes the run's own termination point (6 with
  `bound_relax_factor = 0`, 19 with the default options), every capped
  solve ends at the same place and returns the same point, so the curve
  is flat from there on. In the default run the final step is where the
  multiplier norm jumps: the capped solves return 1.2e4 for caps up to 19
  and 5.0e11 from a cap of 20 on.

The wild swings across adjacent caps in the `Ipopt w/o perturb` rows
(0 → 1.8e4 → 4.8e8 → 3.0e14 → 3.0e14 → 0 → 44.8 → 3.0e14) are the
finding, not noise: the multiplier set is unbounded, and where a capped
interior-point run lands on it is uncontrolled. ISFD's three rows climb
monotonically to the bounded value 0.585.

## `summary.csv` — roll-up of the trajectory run

Per solver: `iterations` counts the recorded points of the trajectory grid
above (61 for the Ipopt arms — not their own termination counts, which are
in `certify.log`), and `max_dual` is the maximum of `lambda_hat_E_inf`
over the last 20% of recorded points.

These files are written by `scripts/waternet/run_all.jl`, `certify.jl`,
and `reduction_comparison.jl`.

## `reduction_comparison.csv` — does the result depend on the reduction routine?

The paper's table reports all three routines at ε_feas = 1e-5. Its ProxLin
row comes from `certify.log`, and its PG and GN rows are the ε_feas = 1e-5
rows of this file. This file runs the same configuration with all three routines, at the reported feasibility
tolerance ε_feas = 1e-5 and at the tighter 1e-6, with ε_stat = 1e-4
throughout, produced by `scripts/waternet/reduction_comparison.jl`. The shipped
`certify.log` and `reduction_comparison.csv` label the residual `r_fp` (see
`results/README.md`).

| reduction | ε_feas | status | iters | ‖λ̂_E‖∞ | ‖c⁺(w)‖₂ | r_prox |
|---|---|---|---|---|---|---|
| ProxLin | 1e-5 | stopping criterion met | 3 | 5.9e-1 | 1.8e-10 | 1.6e-7 |
| PG | 1e-5 | stopping criterion met | 47 | 6.2e-1 | 9.2e-6 | 3.8e-6 |
| GN | 1e-5 | stopping criterion met | 4 | 6.2e-1 | 5.9e-6 | 3.2e-5 |
| ProxLin | 1e-6 | stopping criterion met | 3 | 5.9e-1 | 1.8e-10 | 1.6e-7 |
| PG | 1e-6 | stopping criterion met | 58 | 6.2e-1 | 7.5e-7 | 9.7e-7 |
| GN | 1e-6 | iteration limit | 5000 | 6.2e-1 | 5.9e-6 | 6.6e-8 |

All three return equality multipliers of order one, against Ipopt's 5.0e11
and 3.0e14, so the bounded-multiplier conclusion does not depend on which
routine is used. The `lambda0_bar` column shows the Fritz-John weight stays
away from zero in every case (0.365 for ProxLin, 0.331 for PG and GN).

At the reported tolerances all three routines meet the stopping criterion,
GN in 4 iterations. At ε_feas = 1e-6 GN instead runs to the 5000-iteration
cap: its iterate stops changing at iteration 4 with ‖c⁺(w)‖₂ = 5.9e-6,
which satisfies 1e-5 and misses 1e-6 by a factor of about six, and the
reduction returns a zero step from there on. The PG run at 1e-6 reaches a
tighter point in 58 iterations.
