# QCQP results: which setting is which

Two instance settings:

| | **paper setting** | **code setting** |
|---|---|---|
| instances follow | the *text* of [Boob2025], Section 8.1 | the *code* of [Boob2025] (obtained on request) |
| `setting` value in the CSVs | `pcvx`, `pncvx` (p = paper) | `cvx`, `ncvx` |
| m (constraints) | 10 convex / 10 nonconvex | 9 convex / 10 nonconvex |
| D diagonal | U[0, 100] convex / U[0, 100] nonconvex | U[0.001, 100] convex / U[1, 1000] nonconvex |
| per-instance cells | `cells_paper/` | `cells_code/` |
| LCPG stepsize check | `lmax_check_paper.csv` | `lmax_check_code.csv` |
| role | behind the paper's two QCQP tables | side-by-side comparability with the numbers printed in [Boob2025] |

## How the instances are generated

Common construction (both settings, per [Boob2025], Section 8.1): for each
of the m quadratic components, `Q_i = V' * diag(D) * V` with `V` sparse of
density 0.01 and nonzeros U[0,1], linear terms `b_i = randn + 10`, right-hand
sides `c_i = -10`, and the ball constraint `||x|| <= sqrt(20)`. The
nonconvex variant builds `P_i` the same way and sets `Q_i = P_i - 10 I` on
the objective and the general constraints (ball unshifted). Grid: n in
{500, 1000, 2000, 3000, 4000}, 5 seeds each.

The two settings differ only in the parameters shown in the table: the
code of [Boob2025] uses m = 9 for the convex variant and different D ranges than the
printed text. The paper-setting instances are regenerated bit-exactly by
`scripts/qcqp/dump_paper_exact_instances.py` (numpy seed 111 re-seeded per
dimension). The code-setting instances come from the generator of [Boob2025],
which is not publicly released (obtained on request). See `data/README.md` for the `.mat` layout.

## Files

Each `cell_<setting>_n<N>_s<SEED>.csv` is one instance: two rows (ISMFD and
LCPG on the same instance) with final objective, the shared fixed-point KKT
residual, iterations, wall time, and pass/fail at the 1e-4 stopping
criterion. The ISMFD rows of the two n = 4000, seed 3 cells come from a rerun
with the PG reduction routine, see the section below.

Aggregates over the cells:

* `tables.tex` — the paper's two QCQP tables, built from `cells_paper/` by
  `scripts/qcqp/make_tables.py` (`--code` builds the code-setting version).
* `qcqp_summary.csv` — per-(setting, n) means over the five seeds, all four
  settings in one file.
* `lmax_check_*.csv` — one row per instance matrix: LCPG's step sizes need
  the gradient Lipschitz constant `L_i = ||Q_i||_2` of each component,
  which the code of [Boob2025] estimates with ARPACK. These files compare every estimate against the
  exact spectral norm (`scripts/qcqp/check_lmax.jl`). Worst relative gap
  across all matrices: about 5e-10, so LCPG's step sizes were sound.
* `reduction_trigger_paper.csv` — one row per paper-setting cell from a
  50-cell check run on PACE on 2026-09-19 (job 13344962): ISMFD's reduction
  calls and steps, iteration count and residual under ProxLin and under PG,
  whether the two agree, and the largest infeasibility along the
  trajectory. It is an iteration record, not a timing record (that job had
  four cores).

## Regularization floor, reduction routine, and the objective constant

The 50 cells in `cells_paper/` were produced on PACE on 2026-09-28 by
`scripts/qcqp/run_qcqp.jl`, one job per cell, each solving both methods in
one invocation. Three settings differ from the campaign that preceded them.

`M_lower = 0.1` replaces `1e-6`, so all three experiments of the paper now
share `M_lower = 0.1`, `beta = 1e-3` and `theta = 500`. A 50-cell comparison
of the two values (PACE jobs 13686997-13687006) found every objective equal
to within 1.7e-10, every success count equal, and one capped run under each.
Iterations move in both directions, from -32% to +100%, and the total wall
time of ISMFD across the grid falls by about 15%. The one cell that pays is
the nonconvex instance at n = 500, whose median goes from 243 to 485.

`theta = 500` replaces `1000`, which was the implementation default rather
than a choice. It is read only by the reduction step, which these runs enter
in 2 of the 50 cells, and those two reproduce exactly under either value
(job 13681972).

The reported objective no longer includes the constant `c[1] = -10` that the
generator of [Boob2025] writes into the objective row, so the value matches
the objective as the paper states it. The constant shifts every objective by
the same amount and changes no iterate, so only this column moved. Readers
comparing with the Table 3 of [Boob2025], whose values include the constant,
should subtract 10 from the objectives here.

## Dispersion across the five QCQP instances

Each entry of the paper's two QCQP tables aggregates the five instances of
one dimension (mean objective, median iterations, time and residual, see
`scripts/qcqp/make_tables.py`). The ranges below show the variability
behind those means and medians. Each range is the min--max range across the
five instances of the paper setting, read directly from the cell files in
`cells_paper/`. Runs stopped at the 1000-iteration cap are included in these
ranges, consistent with the manuscript aggregation rule, so a range ending
at 1000 contains at least one capped run. Times are wall-clock seconds
rounded to the precision shown.

| family, n | ISMFD iterations | ISMFD time (s) | LCPG iterations | LCPG time (s) |
|---|---|---|---|---|
| convex, 500 | 107--377 | 2.6--7.6 | 445--1000 | 93--200 |
| convex, 1000 | 89--148 | 7.5--11.6 | 558--635 | 240--275 |
| convex, 2000 | 85--126 | 30.4--45.9 | 954--1000 | 963--1034 |
| convex, 3000 | 131--154 | 117--134 | 1000--1000 | 1645--1750 |
| convex, 4000 | 112--137 | 221--276 | 1000--1000 | 2080--2369 |
| nonconvex, 500 | 351--1000 | 7.9--21.3 | 781--1000 | 162--206 |
| nonconvex, 1000 | 152--186 | 11.2--14.5 | 688--827 | 312--355 |
| nonconvex, 2000 | 92--112 | 31.6--36.8 | 1000--1000 | 976--1164 |
| nonconvex, 3000 | 134--148 | 123--131 | 1000--1000 | 1594--1666 |
| nonconvex, 4000 | 112--132 | 217--253 | 1000--1000 | 2035--2189 |

Comparison setup (stopping criterion, feasibility tolerance, LCPG
translation): `scripts/qcqp/README.md`.
