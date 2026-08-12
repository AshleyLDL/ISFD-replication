# Results

Every file here was produced by the scripts in `scripts/` running against the
single `src/` tree of this repository, in one full campaign on a Linux cluster
(Julia 1.12.5, 4 cores per cell, 3600 s per CUTEst cell). Nothing is carried
over from development runs.

## `cutest/`

* `raw_{PG,GN,PL}_{fo,sob}/<PROBLEM>.csv` — one row per (problem, variant)
  cell, exactly as written by `scripts/cutest/run_cutest.jl`. 6 × 344 = 2064
  cells. `python3 scripts/cutest/aggregate.py` turns them into the benchmark
  table:

  | variant | success / 344 |
  |---|---|
  | PG-fo | 267 | 
  | PG-sob | 270 |
  | GN-fo | 286 |
  | GN-sob | 289 |
  | PL-fo | 294 |
  | PL-sob | 305 |

* `fo_so_iterations_{PG,GN,PL}.csv` — per-problem iteration counts of the
  scalar versus curvature-enhanced variant, the input of
  `scripts/figures/make_scatter.py`.

Cells that report `TIME_LIMIT` are the only source of run-to-run variation:
their iteration count depends on how fast the node was during the 3600 s
budget. Success/failure verdicts are reproducible.

## `qcqp/`

* `cells/cell_{cvx,ncvx}_n<N>_s<SEED>.csv` — the 50 instance cells written by
  `scripts/qcqp/run_qcqp.jl`; each holds the ISMFD row and the LCPG row for
  that instance.
* `qcqp_summary.csv` — all cells in one table (`python3
  scripts/qcqp/aggregate.py`).
* `tables.tex` — the paper's two comparison tables
  (`python3 scripts/qcqp/make_tables.py`). Objective values are means over the
  five seeds; iterations, times and residuals are medians.

The two methods are compared under identical conditions: the same shared
fixed-point KKT residual at 1e-4 (`shared_residual` in
`scripts/qcqp/qcqp_lib.jl`, applied to whatever point and multipliers each
method returns), the same Clarabel subproblem tolerance 1e-10, LCPG's stepsize
constants `L_i` computed by the authors' own ARPACK call, and a warm-up of both
solvers before the timed run so no reported time contains Julia's first-call
compilation.

Median iterations, and how many of the five seeds met the residual:

| setting | n | ISMFD | LCPG |
|---|---|---|---|
| cvx | 500 | 148 (5/5) | 481 (4/5) |
| cvx | 1000 | 131 (5/5) | 583 (4/5) |
| cvx | 2000 | 133 (5/5) | cap (2/5) |
| cvx | 3000 | 128 (5/5) | cap (0/5) |
| cvx | 4000 | 153 (5/5) | cap (0/5) |
| ncvx | 500 | 139 (5/5) | 625 (3/5) |
| ncvx | 1000 | 136 (5/5) | 875 (5/5) |
| ncvx | 2000 | 171 (5/5) | cap (0/5) |
| ncvx | 3000 | 296 (5/5) | cap (0/5) |
| ncvx | 4000 | 299 (5/5) | cap (0/5) |

("cap" = the 1000-iteration budget.) ISMFD's iteration counts are bit-identical
across independent runs. LCPG's vary by about one percent between runs — its
level subproblems are solved by an interior-point method, and multi-threaded
BLAS does not fix the summation order — which occasionally flips a seed that
finishes near the iteration cap.

## `waternet/`

* `dual_trajectories.csv`, `summary.csv` — `scripts/waternet/run_all.jl`.
* `certify.log` — `scripts/waternet/certify.jl`: the certificate cells of the
  paper's table (max dual, |h1-h1*|, stationarity, complementarity, strict
  complementarity) at the returned point.
* `lambda0_sweep.csv` — `scripts/waternet/lambda0_sweep.jl`, 56 starting
  points × {reselection off, on}.

## `bqw/`

* `summary.csv`, `trajectories.csv` — `scripts/bqw/run_all.jl`.
* `fig_multipliers.png` — `python3 scripts/bqw/plot_results.py`, from
  `trajectories.csv`.

The ISMFD and BQW-Algorithm-1 rows are deterministic. The Ipopt rows on P1
vary slightly between runs: P1 has no KKT point, so Ipopt's multipliers
diverge and the value its capped-iteration sweep lands on is not stable
(≈5·10⁷ versus ≈6·10⁷ across runs). The qualitative statement — Ipopt reports
`LOCALLY_SOLVED` with multipliers of order 10⁷ — is unaffected.

## `figures/`

`scatter_fo_sob_v2.pdf` (paper figure) and `scatter_fo_sob_iters.pdf`, from
`scripts/figures/make_scatter.py`.
