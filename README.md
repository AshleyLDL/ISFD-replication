# Replication package: ISMFD — A Feasible-Direction-Type Method for Nonconvex Optimization with Infeasible Starts

[![CI](https://github.com/AshleyLDL/ISMFD-replication/actions/workflows/CI.yml/badge.svg)](https://github.com/AshleyLDL/ISMFD-replication/actions/workflows/CI.yml)

This repository contains the Julia implementation and all experiment scripts
accompanying the paper

> Danlin Li and Johannes Milz, *A Feasible-Direction-Type Method for
> Nonconvex Optimization with Infeasible Starts*, manuscript, 2026.
>
> H. Milton Stewart School of Industrial and Systems Engineering,
> Georgia Institute of Technology, Atlanta, Georgia 30332
> (dli620@gatech.edu, Johannes.Milz@isye.gatech.edu)

The solver implements the ISMFD algorithm: three feasibility-reduction
mechanisms (proximal gradient, regularized Gauss–Newton, prox-linear)
sharing one reduction line search, and the optional curvature-enhanced
variant (second-order subproblem with the matching acceptance tests).
Stationarity is measured by the paper's fixed-point residual, in its
Fritz–John and KKT normalizations (see `docs/paper_mapping.md`).

## Layout

```
src/        Julia package (module ISMFD)
scripts/    experiment drivers, one subdirectory per paper experiment
data/       CUTEst problem list and QCQP instance files (see data/README.md)
results/    raw outputs behind every table and figure of the paper
docs/       paper-to-code mapping, multiplier note, references
```

## Requirements

* Julia 1.12.x (the campaigns ran 1.12.5, and the committed Manifests pin
  1.12 stdlib versions, so older releases will not instantiate). There are two
  environments, both pinned by a committed `Manifest.toml`:

  ```
  julia --project=. -e 'using Pkg; Pkg.instantiate()'         # the solver
  julia --project=scripts -e 'using Pkg; Pkg.instantiate()'   # + CUTEst, Ipopt, JuMP, MAT, Arpack
  ```

  The solver itself needs neither CUTEst nor Ipopt, so `--project=.` stays
  light. The experiment drivers run with `--project=scripts`.
* The CUTEst experiments additionally require a working CUTEst installation
  (the `CUTEst.jl` artifact handles this automatically on Linux) and the
  decoded SIF problems for the 344 instances in `data/tasks_cutest_344.txt`.
  Decode a problem once before using the drivers (they pass `decode=false`),
  e.g. `julia --project=scripts -e 'using CUTEst; finalize(CUTEstModel{Float64}("READING6"))'`.
* Python 3 with `matplotlib` (figures) and `numpy` + `scipy` (QCQP
  instance regeneration; versions pinned in `scripts/qcqp/requirements.txt`,
  verified under Python 3.9). The aggregation scripts use only the
  standard library.
* The Ipopt comparison rows (drinking-water experiment) use JuMP with
  `Ipopt.jl`. `NLPModelsIpopt` is used by the degenerate-families suite.

## Replicating the paper's tables and figures

| Paper item | Command |
|---|---|
| Table: degenerate drinking-water problem (Haeser–Hinder–Ye) | `julia --project=scripts scripts/waternet/run_all.jl`. Table cells: `scripts/waternet/certify.jl` (→ `results/waternet/certify.log`). λ₀ sweep: `scripts/waternet/lambda0_sweep.jl` |
| Table: CUTEst benchmark (6 variants × 344 problems) | submit `scripts/cutest/run_cutest.sbatch` for each `(REST, ARM)` in `{PG,GN,PL}×{fo,sob}` (`fo` = scalar-regularized, `sob` = curvature-enhanced, `PL` = the paper's ProxLin, see the header of that file). Then aggregate the per-problem CSVs under `results/cutest/raw_*` |
| Figures: iterations scatter and ratio histograms (scalar vs curvature-enhanced) | `python3 scripts/cutest/make_scatter_split.py` (reads `results/cutest/scalar_vs_curvature_iterations_*.csv`) |
| Tables: convex / nonconvex QCQP vs LCPG | `julia --project=scripts scripts/qcqp/run_qcqp.jl SETTING N SEED OUT.csv` over `{pcvx,pncvx} × {500,1000,2000,3000,4000} × {1..5}` (the paper setting, see `results/qcqp/README.md`), then `python3 scripts/qcqp/make_tables.py`. Code setting: `{cvx,ncvx}` and `--code` |

To reproduce everything that fits on a workstation in one command
(drinking-water, one QCQP cell, one CUTEst anchor problem):

```
bash scripts/reproduce_small.sh
```

Single-problem sanity anchor (fast, reproduces one campaign row — iteration
count and verdict exactly on any platform, residual digits exactly on the
campaign's Linux x86-64 nodes):

```
ARM=fo julia --project=scripts scripts/cutest/run_cutest.jl READING6 PG /tmp/r6.csv
# expected: success=true iters=808 kkt=9.943276e-05
```

After the SLURM campaign, `python3 scripts/cutest/aggregate.py` prints the
per-variant success counts of the benchmark table.

Two further checks that back up claims in the text rather than a table:

```
julia --project=scripts scripts/cutest/anchors.jl      # two campaign rows (see note above; also run by CI on every push)
julia --project=scripts scripts/waternet/lambda0_sweep.jl   # 56 starts, reselection sweep
```

`results/` already contains the raw outputs used in the paper, so every table
can be re-derived without re-running the (multi-day) CUTEst campaign.

## Tests

```
julia --project=. -e 'using Pkg; Pkg.test()'   # solver, on problems with known solutions
python3 test/check_derived_outputs.py          # results/ still follows from the raw data
```

The Julia suite builds its problems in code, so it needs neither the CUTEst
collection nor the QCQP instance files: it checks the solver against analytic
solutions, the algorithmic rules of the paper (Fritz–John normalization, the M
carry, the reduction trigger, the termination modes), and the behavior
of the degenerate test problems — the drinking-water problem solved
in three steps with bounded multipliers, and a pair of Fritz–John examples
where one problem has a KKT point and the other does not.

The Python check regenerates every derived artifact in `results/` from the raw
per-cell outputs and compares, so a data update that forgets to rebuild a table
fails the check. Both run on every push via `.github/workflows/CI.yml`.

## Configuration used throughout the paper

All experiments use the same algorithm configuration (hard-coded or set in the
drivers):

* warm start `M_{k,0} = max(M_lower, M̂_k)` with the ratio-based carry
  (thresholds 0.1/0.9, factors 2 and 1/2, no shrink on reduction iterations),
* acceptance tests (5a)–(5c),
* stopping criterion = KKT residual ≤ 1e-4 and feasibility ≤ 1e-5, in all
  three experiments (QCQP uses the shared fixed-point residual, and its
  success flag tests that residual alone, since the feasibility test never
  binds on that family).

Per-experiment settings: all three experiments use `M_lower=0.1`,
`beta=1e-3` and `theta=500`. QCQP additionally sets
`psi0 = alpha*||x||_1` and `feas_slack=1e-7` (see `scripts/qcqp/README.md`).
CUTEst runs the exact acceptance test (5b) with `feas_slack=0`.

In the QCQP comparison both methods are held to identical conditions: the same
shared fixed-point KKT residual at 1e-4, the same Clarabel subproblem tolerance
1e-10, LCPG's stepsize constants from the ARPACK routine of [Boob2025], and a
warm-up of both solvers so no reported time includes Julia's first-call
compilation. See `results/README.md`.

Problems are passed to the solver exactly as given — no objective or
constraint rescaling. (`ISMFD_GMAX` in `scripts/cutest/run_cutest.jl` opts
back into Ipopt-style gradient rescaling for experimentation only, and the
campaign does not use it.)

Each driver hard-codes its configuration, so the tables reproduce without
further tuning.

## Sources of the test problems

* **[HaeserHinderYe2021]** G. Haeser, O. Hinder, Y. Ye, *On the behavior of
  Lagrange multipliers in convex and nonconvex infeasible interior point
  methods*, Mathematical Programming 186 (2021) 257–288 — the drinking-water
  network of `scripts/waternet/`.
* **[Boob2025]** D. Boob, Q. Deng, G. Lan, *Level constrained first order
  methods for function constrained optimization*, Mathematical Programming
  209 (2025) 1–61 — the QCQP instances (Section 8.1) and the LCPG method
  that the QCQP experiment compares against.
* **[GouldOrbanToint2015]** N. I. M. Gould, D. Orban, Ph. L. Toint, *CUTEst:
  a constrained and unconstrained testing environment with safe threads for
  mathematical optimization*, Computational Optimization and Applications 60
  (2015) 545–557 — the benchmark collection.

Full entries are in `docs/references.bib`, with per-problem provenance notes
in `docs/paper_mapping.md`.

## License

MIT — see `LICENSE`.
