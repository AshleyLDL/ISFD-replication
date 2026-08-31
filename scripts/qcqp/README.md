# QCQP comparison: ISMFD vs LCPG

`run_qcqp.jl <setting> <n> <seed> <out.csv>` runs one instance cell — both solvers on
the same `.mat` instance under `data/qcqp_instances/`, graded by the shared
fixed-point residual of eq. (10) (`shared_residual` in `qcqp_lib.jl`).

## Instances

`dump_paper_exact_instances.py` generates the paper's instances
(`data/qcqp_instances/instances_paper_{cvx,ncvx}`): m = 10 quadratic
components per the text of [Boob2025], Section 8.1, D ~ U[0,100], numpy
seed 111 re-seeded per dimension, convex/nonconvex paired draws. The
`instances_boob*` directories hold the code-setting instances from the
generator of [Boob2025] (obtained from the authors on request). Results: `results/qcqp/cells_paper`
(paper tables) and `results/qcqp/cells_code`.

## Feasibility and the acceptance-test tolerance (paper: "remain feasible")

Both methods start at the strictly feasible point x⁰ = 0. LCPG maintains
feasibility by construction. ISMFD runs the acceptance test (5b) with a
numerical tolerance `feas_slack = 1e-7` — the test accepts
`c_i(x+d) ≤ c_i(x)⁺ + 1e-7` — which absorbs the subproblem solver's
finite-precision error on these unscaled quadratic constraints. Measured
over all 50 campaign cells:

* per-constraint violations never exceed the 1e-7 tolerance
  (worst stacked 2-norm along any trajectory: 2.2e-7).
* every returned point is feasible to below 1e-10.

The pass/fail outcome does **not** depend on the tolerance: an A/B rerun
with `feas_slack = 0` (the exact test (5b)) on the same Linux cluster
passes the same 49 of 50 cells, with the same single nonconvex n=500
miss. The tolerance is kept because the exact test is numerically fragile
at the largest sizes — one n=3000 cell then passes by only 8 parts per
million of the 1e-4 threshold, and on macOS one convex n=4000 cell fails
outright — whereas under `feas_slack = 1e-7` the campaign results reproduce
identically on every platform we ran (macOS-ARM medians match the Linux
cluster cell for cell).

## L_i for LCPG

`_lmax` in `qcqp_lib.jl` reproduces the reference implementation's ARPACK
largest-magnitude-eigenvalue call (nev=1, LM, tol=1e-3). `check_lmax.jl`
verifies the estimates against dense spectral norms, written to
`results/qcqp/lmax_check*.csv`. Worst relative gap: 4.9e-10 on the
paper-text instances.
