# Results

Every file here was produced by the scripts in `scripts/` running against the
single `src/` tree of this repository, in one full campaign on a Linux cluster
(Julia 1.12.5, 4 cores per cell, 3600 s per CUTEst cell). Nothing is carried
over from development runs.

All wall-clock times reported in the paper's tables were measured
single-threaded on Intel Xeon nodes of the Georgia Tech PACE Phoenix
cluster (x86_64-linux-gnu; see the platform stamp in
`waternet/certify.log`). Timing comparisons are meaningful within a
table; absolute values vary with node hardware.

Platform note for the water-network table: the IPOPT rows are
x86_64-linux values and regenerate exactly on that platform via
`scripts/waternet/certify.jl`. Because the KKT multiplier set of this
problem is unbounded, IPOPT's terminal state there is sensitive to the
floating-point environment — on macOS-ARM, for example, the
no-bound-relaxation run instead exits `Solve_Succeeded` with
`||y||_inf ~ 1.2e4`, a different point of the same unbounded multiplier
set. The ISMFD row is identical to all displayed digits on every
platform we ran.

## `cutest/`

* `raw_{PG,GN,PL}_{fo,sob}/<PROBLEM>.csv` — one row per (problem, variant)
  cell, exactly as written by `scripts/cutest/run_cutest.jl`. 6 × 344 = 2064
  cells. File-name tokens: `PL` = the paper's ProxLin reduction, `fo` = the
  scalar-regularized formulation, `sob` = the curvature-enhanced variant
  (second-order subproblem and the matching acceptance tests (5a)/(5c)). `python3 scripts/cutest/aggregate.py` turns
  them into the benchmark table:

  | reduction, formulation | success / 344 |
  |---|---|
  | PG, scalar-regularized | 259 |
  | PG, curvature-enhanced | 265 |
  | GN, scalar-regularized | 265 |
  | GN, curvature-enhanced | 276 |
  | ProxLin, scalar-regularized | 282 |
  | ProxLin, curvature-enhanced | 294 |

* `fo_so_iterations_{PG,GN,PL}.csv` — per-problem iteration counts of the
  scalar versus curvature-enhanced runs (rebuilt from the raw cells by
  `python3 scripts/cutest/build_fo_so_csv.py`), the input of
  `scripts/figures/make_scatter_split.py`.

The problem list `data/tasks_cutest_344.txt` is reproduced by
`scripts/cutest/select_problems.jl` (requires a CUTEst/mastsif
installation).

Cells that report `TIME_LIMIT` vary between runs: their iteration count
depends on how fast the node was during the 3600 s budget. In addition, the
`sob` arms' curvature path calls LAPACK/BLAS kernels (`eigmin`, dense
matrix-vector products) whose last-bit rounding differs across CPU
generations: sob cells reproduce bit-for-bit on the same node type, but can
differ in the last digits across types, and one razor-edge cell flips with
the node generation — DIXCHLNG (PG-sob) certifies in 450 iterations in the
shipped tree (Xeon Gold nodes; this is the run counted in PG-sob = 265),
while the same code on an older Xeon generation instead fails at the
iteration cap with residual 1.118e-4. The published counts are the outputs
of the shipped raw trees. All `fo` cells reproduced bit-for-bit on every
node we tested.

## `qcqp/`

* `cells_papertext/cell_{pcvx,pncvx}_n<N>_s<SEED>.csv` — the 50 instance
  cells behind the paper's two QCQP tables. Instances are generated per the
  *text* of Boob et al., Section 8.1 (as printed, in contrast to their
  released code) (m = 10 for both variants, D ~ U[0,100]),
  by `scripts/qcqp/dump_paper_exact_instances.py` (numpy seed 111, re-seeded
  per dimension; the convex and nonconvex generators share the same draws).
* `cells/cell_{cvx,ncvx}_n<N>_s<SEED>.csv` — companion cells on instances
  from the authors' released generator (their code's settings, which differ
  from the paper text in m and the D ranges).
* `qcqp_summary.csv` — all cells of both campaigns in one table
  (`python3 scripts/qcqp/aggregate.py`).
* `tables.tex` — the paper's two comparison tables
  (`python3 scripts/qcqp/make_tables.py > results/qcqp/tables.tex`); add `--companion` for the
  companion tables. Objective values are means over the five instances;
  iterations, times and residuals are medians.
* `lmax_check.csv`, `lmax_check_papertext.csv` — a-posteriori comparison of
  the ARPACK `L_i` estimates with dense spectral norms
  (`scripts/qcqp/check_lmax.jl`); worst relative gap 4.9e-10 on the
  paper-text instances.

The two methods are compared under identical conditions: the same shared
fixed-point residual at 1e-4 (`shared_residual` in
`scripts/qcqp/qcqp_lib.jl`, applied to whatever point and multipliers each
method returns), the same Clarabel subproblem tolerance 1e-10, LCPG's stepsize
constants `L_i` computed by the authors' own ARPACK call, and a warm-up of both
solvers before the timed run so no reported time contains Julia's first-call
compilation. See `scripts/qcqp/README.md` for the feasibility protocol
(`feas_slack = 1e-7`) and the evidence that certification does not depend
on it.

ISMFD's iteration counts are bit-identical across independent runs on the
same platform. LCPG's vary by about one percent between runs — its level
subproblems are solved by an interior-point method, and multi-threaded BLAS
does not fix the summation order — which occasionally flips a seed that
finishes near the iteration cap.

## `waternet/`

* `dual_trajectories.csv`, `summary.csv` — `scripts/waternet/run_all.jl`.
* `certify.log` — `scripts/waternet/certify.jl`: every cell of the paper's
  water-network table (status, iterations, multiplier norms, |h1-h1*|,
  stationarity, complementarity, the shared fixed-point residual) at the
  returned points. The IPOPT dual-norm cell is the equality-multiplier norm
  `||mult_g||_inf`; the max including bound multipliers is logged as a
  diagnostic.
* `lambda0_sweep.csv` — `scripts/waternet/lambda0_sweep.jl`, 56 starting
  points × {reselection off, on}.

## `degenerate/`

The full degenerate test suite behind the paper's appendix theorem on the
maximum-λ̄₀ selection (the paper itself presents only the water network).
**Start with `degenerate/README.md`** — it organizes the 61 problems into
the theorem's 2×2 taxonomy (certificate existence × uniform surjectivity)
with one worked representative per cell. `theorem_check/` holds the
per-instance verification of the assumption.

## `figures/`

`scatter_fo_sob_dots_v3.pdf` and `ratio_bars_pct_v2.pdf` (the paper's two
figures), regenerated by `python3 scripts/figures/make_scatter_split.py`
from `results/cutest/fo_so_iterations_*.csv`.
