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
of the m quadratic components, `Q_i = A' * diag(D) * A` with `A` sparse of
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

## The reduction routine and the two rerun ISMFD rows

The driver (`scripts/qcqp/qcqp_lib.jl`) runs ISMFD with the PG reduction
routine, the one the convergence analysis covers. The campaign that produced
`cells_paper/` ran the driver with ProxLin. On this family the Step-3
trigger fires in only 2 of the 50 paper-setting runs, the convex and the
nonconvex instance at n = 4000, seed 3 (`reduction_trigger_paper.csv`,
which also records that the two routines give identical iteration counts
and residuals in every cell). In the other 48 runs the reduction
routine is never entered, so the solver executes the same instructions
whichever routine is configured, and those cells are what the current
driver produces.

The two firing cells were rerun with the current driver on PACE on
2026-09-19 (jobs 13353034 and 13353035, one core and 16 GB each, the same
job form as the campaign). Every field the algorithms determine reproduced
exactly, for both methods: objective, residual, iteration count and the
pass/fail flag. Only the wall times differ.

| n = 4000, seed 3 | campaign (ProxLin driver) | rerun (PG driver) | n = 4000 median in `tables.tex` |
|---|---|---|---|
| convex, ISMFD time | 338.9 s | 326.6 s | 294 s |
| nonconvex, ISMFD time | 338.1 s | 345.1 s | 319 s |
| convex, LCPG time | 2339.2 s | 2119.2 s | 2339 s |
| nonconvex, LCPG time | 2126.5 s | 2107.6 s | 2136 s |

The ISMFD rows of these two cells in `cells_paper/` are the rerun rows,
since ISMFD is the method the change of routine affects. Both lie above
their dimension's median, so every entry of `tables.tex` is unchanged. The
LCPG rows are the campaign's: LCPG is untouched by the change of reduction
routine, which acts only in ISMFD's Step 3, and its rerun times differ only
through machine load (the campaign ran several of these single-core jobs on
one node at once).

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
| convex, 500 | 137--218 | 3.1--5.1 | 445--1000 | 99--200 |
| convex, 1000 | 121--136 | 9.9--11.1 | 558--635 | 229--259 |
| convex, 2000 | 124--134 | 41.9--50.8 | 954--1000 | 960--1027 |
| convex, 3000 | 117--146 | 112--136 | 1000--1000 | 1653--1774 |
| convex, 4000 | 144--162 | 273--327 | 1000--1000 | 2127--2419 |
| nonconvex, 500 | 211--1000 | 4.7--21.1 | 781--1000 | 152--197 |
| nonconvex, 1000 | 139--153 | 13.1--15.2 | 688--827 | 321--366 |
| nonconvex, 2000 | 136--145 | 46.8--50.7 | 1000--1000 | 971--1231 |
| nonconvex, 3000 | 114--190 | 108--166 | 1000--1000 | 1605--1713 |
| nonconvex, 4000 | 138--172 | 279--345 | 1000--1000 | 2065--2253 |

Comparison setup (stopping criterion, feasibility tolerance, LCPG
translation): `scripts/qcqp/README.md`.
