# QCQP comparison: ISMFD vs LCPG

| script | role |
|---|---|
| `run_qcqp.jl` | solve one instance cell: runs ISMFD (the `src/` package) and LCPG (`lcpg_clarabel` from `qcqp_lib.jl`) on the same `.mat` instance → one two-row cell CSV |
| `qcqp_lib.jl` | common code loaded by the scripts above, not run directly: instance loading, the shared fixed-point residual (`shared_residual`), and LCPG (a Julia translation of the Python reference implementation of [Boob2025]) |
| `dump_paper_exact_instances.py` | generate the paper-setting instances bit-exactly (numpy seed 111) |
| `check_lmax.jl` | verify LCPG's ARPACK-estimated gradient Lipschitz constants `L_i` against exact spectral norms |
| `aggregate.py` | all cells → `results/qcqp/qcqp_summary.csv` |
| `make_tables.py` | paper-setting cells → `results/qcqp/tables.tex` (`--code` builds the code-setting tables) |

ISMFD itself is not implemented in this folder: `run_qcqp.jl` constructs an
`ISMFDSolver` from the `src/` package — the same solver the CUTEst and
drinking-water experiments use — and calls `solve!`. LCPG *is* implemented
here, as `lcpg_clarabel` in `qcqp_lib.jl`. The driver runs the two methods
back to back on the same loaded instance and grades both terminal points
with the same `shared_residual`, so nothing about the setup can differ
between them.

**Stopping criterion**: both methods stop when the shared fixed-point KKT
residual is at most 1e-4, and both solve their Clarabel subproblems at
tolerance 1e-10.

**Budget per cell**: 1000 iterations for both methods (the optional MAXIT
argument; the campaign uses the default).

**Reduction routine**: PG (`ProximalGradientSolver`), the routine the
convergence analysis covers. The choice makes essentially no difference on
this family: both methods start at the strictly feasible x⁰ = 0 and the
acceptance test keeps the iterates feasible to about 2e-7 along every
trajectory, so the Step-3 trigger fires in only 2 of the 50 paper-set runs
(both at n = 4000, seed 3). A 50-cell run under PG and under ProxLin gives
identical iteration counts, residuals and objectives (per-cell record in
`results/qcqp/reduction_trigger_paper.csv`), so the comparison measures
the main step rather than the reduction routine.

The campaign behind `results/qcqp/cells_paper/` ran the driver with
ProxLin. Its iteration counts, residuals, objectives and success counts
are unchanged under PG, verified cell by cell. The two runs that do invoke
the reduction take a different path under the two routines, since ProxLin
runs its 100 backtracking trials there where PG accepts on the first. Both
were rerun with the PG driver, and the ISMFD rows of those two cells in
`results/qcqp/cells_paper/` are from that rerun, the LCPG rows being the
campaign's, see `results/qcqp/README.md` for the comparison. Every field
the algorithms determine reproduced exactly. The wall times moved by -12 s
and +7 s, within run-to-run variation, and stay above the n = 4000
medians, so the tables are unchanged.

**Step-size cap and regularization floor**: `theta = 500`, the same value
the CUTEst and drinking-water experiments use, and `M_lower = 1e-6`, which
they do not.

`theta` caps the displacement of a reduction step, `||s|| <= theta ||c+||`,
and is read in one place only (`solve_reduction`, called from
`src/solver.jl`). The reduction is entered in 2 of the 50 runs, so the
other 48 never read it. Running those two cells under `theta = 500` and
`theta = 1000` on PACE (job 13681972) gives identical objectives,
residuals and iteration counts, so the archived cells hold under either
value.

`M_lower` is a different matter, and is why this experiment does not share
the value used elsewhere. It sets where the doubling search starts, and
these instances are badly scaled: `||Q_i||` ranges from about 615 to 2.2e4
across the paper-setting matrices (`results/qcqp/lmax_check_paper.csv`), so
the search has to begin far below the floor that suits CUTEst and the
drinking-water problem. A four-cell check on PACE (job 13682243) at
`M_lower = 0.1` reaches the same objectives but moves iteration counts by
-23% to +184%, the worst case being the nonconvex instance at n = 500,
which goes from 243 to 690 iterations. The reported tables therefore keep
`M_lower = 1e-6`.

## Running

Regenerate the paper-set instances first (numpy seed 111, re-seeded per
variant and dimension; the generator writes `instances_paper_{cvx,ncvx}`
into the current directory, so run it from `data/qcqp_instances/`).
With the pinned numpy/scipy the output reproduces the shipped instances
exactly:

```
pip install -r scripts/qcqp/requirements.txt
cd data/qcqp_instances && python3 ../../scripts/qcqp/dump_paper_exact_instances.py
```

Then, from the repository root:

```
julia --project=scripts scripts/qcqp/run_qcqp.jl pcvx 500 1 results/qcqp/cells_paper/cell_pcvx_n500_s1.csv
python3 scripts/qcqp/aggregate.py
python3 scripts/qcqp/make_tables.py > results/qcqp/tables.tex
```

Settings: `pcvx`/`pncvx` (paper setting), `cvx`/`ncvx` (code setting).
The full campaign runs settings × n in {500, 1000, 2000, 3000, 4000} ×
seeds 1..5.

## Instances

`dump_paper_exact_instances.py` generates the paper-setting instances
(`data/qcqp_instances/instances_paper_{cvx,ncvx}`): m = 10 quadratic
constraints per the text of [Boob2025], Section 8.1, D ~ U[0, 100], numpy
seed 111 re-seeded per dimension, convex/nonconvex paired draws. The
`instances_boob*` directories hold the code-setting instances from the
generator of [Boob2025] (obtained from the authors on request). Results:
`results/qcqp/cells_paper` (paper tables) and `results/qcqp/cells_code`.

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

## Gradient Lipschitz constants for LCPG

LCPG's step sizes use the gradient Lipschitz constant of each quadratic
component, `L_i = ||Q_i||_2` (the spectral norm). `_lmax` in `qcqp_lib.jl`
reproduces the reference implementation's ARPACK call: request one
eigenvalue (`nev = 1`), the one of largest magnitude (`LM`), at ARPACK
convergence tolerance `1e-3`. `check_lmax.jl`
verifies the estimates against dense spectral norms, written to
`results/qcqp/lmax_check*.csv`. Worst relative gap: 4.9e-10 on the
paper-text instances.
