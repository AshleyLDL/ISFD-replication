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
  `scripts/qcqp/run_qcqp.jl`; each holds the ISMFD row and the LCPG row at the
  shared tolerance 1e-4.
* `lcpg_subtol/` — the same 50 instances with LCPG's *subproblem* tolerance
  tightened to 1e-10 (the value ISMFD uses), from
  `scripts/qcqp/run_qcqp_subtol.jl`.
* `qcqp_summary.csv` — all three methods in one table, built from the cells by
  `python3 scripts/qcqp/aggregate.py`, which also prints the per-(setting, n)
  means behind the paper's comparison:

  | setting | n | ISMFD | LCPG | LCPG (subtol 1e-10) |
  |---|---|---|---|---|
  | cvx | 500 | 157.4 (5/5) | 576.6 (4/5) | 576.4 (4/5) |
  | cvx | 1000 | 126.4 (5/5) | 655.2 (4/5) | 651.2 (5/5) |
  | cvx | 2000–4000 | 125–153 (5/5) | cap (0/5) | cap (0/5) |
  | ncvx | 500 | 170.4 (5/5) | 841.0 (2/5) | 762.8 (4/5) |
  | ncvx | 1000 | 144.4 (5/5) | 920.4 (3/5) | 876.2 (5/5) |
  | ncvx | 2000–4000 | 182–289 (5/5) | cap (0/5) | cap (0/5) |

  (mean iterations over the 5 seeds, in brackets the number certified at
  1e-4; "cap" = all seeds hit the 1000-iteration budget.)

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
