# Results

Every file here was produced by the scripts in `scripts/` running against the
single `src/` tree of this repository, in one full campaign on a Linux cluster
(Julia 1.12.5, 4 cores per cell, 3600 s per CUTEst cell). Nothing is carried
over from development runs, with the one exception noted under `waternet/`.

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
  `scripts/qcqp/run_qcqp.jl`; each holds the ISMFD and the LCPG row at the
  shared tolerance 1e-4.
* `qcqp_qshrink_all.csv` — ISMFD rows collected across the grid (paper table).
* `results_lcpg_subtol/` — LCPG run to the tighter subproblem tolerance
  1e-10, the comparison rows discussed in the text.

## `waternet/`

* `dual_trajectories.csv`, `summary.csv` — `scripts/waternet/run_all.jl`.
* `certify.log` — `scripts/waternet/certify.jl`: the certificate cells of the
  paper's table (max dual, |h1-h1*|, stationarity, complementarity, strict
  complementarity) at the returned point.
* `lambda0_sweep.csv` — `scripts/waternet/lambda0_sweep.jl`, 56 starting
  points × {reselection off, on}.
* `onephase.csv` — **the one archived file**: the OnePhase (Hinder–Ye) row
  needs OnePhase.jl, which pins an incompatible JuMP/MOI generation and is
  therefore not in this repository's `Manifest.toml`. See
  `scripts/waternet/recorders_onephase.jl` to regenerate it in a separate
  environment.
* `ismfd.csv`, `ipopt_noperturb.csv`, `ipopt_perturb.csv`, `run.log` — earlier
  per-iteration dual records kept for provenance; superseded by
  `dual_trajectories.csv`.

## `bqw/`

* `summary.csv`, `trajectories.csv` — `scripts/bqw/run_all.jl`.
* `fig_multipliers.png` — multiplier-behavior figure built from
  `trajectories.csv`.

The ISMFD and BQW-Algorithm-1 rows are deterministic. The Ipopt rows on P1
vary slightly between runs: P1 has no KKT point, so Ipopt's multipliers
diverge and the value its capped-iteration sweep lands on is not stable
(≈5·10⁷ versus ≈6·10⁷ across runs). The qualitative statement — Ipopt reports
`LOCALLY_SOLVED` with multipliers of order 10⁷ — is unaffected.

## `figures/`

`scatter_fo_sob_v2.pdf` (paper figure) and `scatter_fo_sob_iters.pdf`, from
`scripts/figures/make_scatter.py`.
