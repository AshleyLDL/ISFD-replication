# QCQP comparison: ISFD vs LCPG

| script | role |
|---|---|
| `run_qcqp.jl` | solve one instance cell: runs ISFD (the `src/` package) and LCPG (`lcpg_clarabel` from `qcqp_lib.jl`) on the same `.mat` instance → one two-row cell CSV |
| `qcqp_lib.jl` | common code loaded by the scripts above, not run directly: instance loading, the shared fixed-point residual (`shared_residual`), and LCPG (a Julia translation of the Python reference implementation of [Boob2025]) |
| `dump_paper_exact_instances.py` | generate the paper-setting instances bit-exactly (numpy seed 111) |
| `check_lmax.jl` | verify LCPG's ARPACK-estimated gradient Lipschitz constants `L_i` against exact spectral norms |
| `aggregate.py` | all cells → `results/qcqp/qcqp_summary.csv` |
| `make_tables.py` | paper-setting cells → `results/qcqp/tables.tex` (`--code` builds the code-setting tables) |
| `custom_stopping_example.jl` | run one instance with the paper's stopping rule and with a rule of your choice (see "Trying another stopping rule") |

ISFD itself is not implemented in this folder: `run_qcqp.jl` constructs an
`ISFDSolver` from the `src/` package — the same solver the CUTEst and
drinking-water experiments use — and calls `solve!`. LCPG *is* implemented
here, as `lcpg_clarabel` in `qcqp_lib.jl`. The driver runs the two methods
back to back on the same loaded instance and grades both terminal points
with the same `shared_residual`, so nothing about the setup can differ
between them.

**Stopping criterion**: both methods stop when the shared fixed-point KKT
residual is at most 1e-4 and their constraint violation at most 1e-5 (the
same pair of tolerances as the CUTEst and drinking-water experiments), and
both solve their Clarabel subproblems at
tolerance 1e-10. The feasibility test never binds on this family: the
largest infeasibility along any ISFD trajectory is 2.2e-7
(`results/qcqp/reduction_trigger_paper.csv`), LCPG's iterates are strictly
feasible by construction, and the two n = 4000, seed 3 cells re-run with
the tighter value (PACE jobs 13761237 and 13761238) reproduce the archived
cells exactly in every field the algorithms determine. The reference
implementation of [Boob2025] stops LCPG when
max(relative step, |Δψ|) falls below its `tol = 1e-4`, within the same
1000-iteration cap, so the threshold and the cap are theirs, applied here
to the shared residual instead of to their relative-change measure.

**Budget per cell**: 1000 iterations for both methods (the optional MAXIT
argument; the campaign uses the default).

**Reduction routine**: PG (`ProximalGradientSolver`), the routine the
convergence analysis covers. The choice makes essentially no difference on
this family: both methods start at the strictly feasible x⁰ = 0 and the
acceptance test keeps the iterates feasible to about 2e-7 along every
trajectory, so the Step-3 trigger fires in only 2 of the 50 paper-set runs.
A 50-cell run under PG and under ProxLin gives identical iteration counts,
residuals and objectives (per-cell record in
`results/qcqp/reduction_trigger_paper.csv`), so the comparison measures the
main step rather than the reduction routine.

**Solver parameters**: `M_lower = 0.1`, `beta = 1e-3`, `theta = 500`, the
same values the CUTEst and drinking-water experiments use. This experiment
also sets `psi0 = alpha*||x||_1` and `feas_slack = 1e-7`, which the others
do not, for the reasons given in the feasibility section below.

`M_lower` was `1e-6` in an earlier campaign, and the two values were
compared over all 50 cells on PACE (jobs 13686997-13687006). Objectives
agree to within 1.7e-10, every success count agrees, and there is one
capped run under each. Iteration counts move in both directions, from -32%
to +100%, and ISFD's total wall time over the grid falls by about 15%
under 0.1. The cell that pays is the nonconvex instance at n = 500, whose
median rises from 243 to 485.

`theta` caps the displacement of a reduction step, `||s|| <= theta ||c+||`,
and is read in one place only (`solve_reduction`, called from
`src/solver.jl`), so the 48 cells that never enter the reduction cannot see
it. The two that do reproduce exactly under `theta = 500` and `theta =
1000` (job 13681972).

**Objective constant**: `qcqp_obj` omits `c[1]`, the constant the generator
of [Boob2025] writes into the objective row, so the reported value matches
the objective as the paper states it. The constant shifts every objective
equally and changes no iterate. The Table 3 of [Boob2025] includes it, so
subtract 10 from the objectives here before comparing with theirs.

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

## Trying another stopping rule

The tables use the stopping rule of the paper: a method stops once
r_fp(x, 1, λ̂) ≤ 1e-4 and ‖c⁺(x)‖₂ ≤ 1e-5. To try a different rule, pass a
function to `run_cell` as `stop_callback`. The function replaces the paper's
rule for both methods and the run stops when it returns `true`. Without it,
both methods use the paper's rule exactly as in the tables.

After every iteration, both methods call the function with the same NamedTuple:

| Field | Meaning |
|---|---|
| `method` | `"ISFD"` or `"LCPG"` |
| `iter` | iteration count |
| `x` | current point |
| `lambda` | inequality multipliers (for ISFD, bar λ_I / bar λ_0) |
| `kkt`, `R1`, `comp` | `shared_residual` at (`x`, `lambda`): the residual r_fp and its stationarity and complementarity parts |
| `feas` | ‖c⁺(x)‖₂ |
| `obj` | objective value, without the constant |
| `native_stop` | whether the paper's rule would stop at this iteration |
| `boob_resi` | LCPG only: the quantity of the native stopping rule of [Boob2025] |

Examples:

```julia
include("scripts/qcqp/qcqp_lib.jl")
run_cell(Q, b, c, 1.0; stop_callback = st -> st.kkt <= 1e-6 && st.feas <= 1e-5)   # tighter residual
run_cell(Q, b, c, 1.0; stop_callback = st -> st.native_stop || st.iter >= 200)      # the paper's rule, at most 200 iterations
run_cell(Q, b, c, 1.0; stop_callback = st -> st.method == "LCPG" ? st.boob_resi <= 1e-4 : st.native_stop)
```

`custom_stopping_example.jl` runs one instance with the paper's rule and with
a rule of your choice and prints both results:

```
julia --project=scripts scripts/qcqp/custom_stopping_example.jl pcvx 500 1
```

The rule is called with the method's current state, so a rule that uses a
field that is not in the table above raises an error at the first iteration.
LCPG's step-size constants come from ARPACK, whose start vector changes on
each call within one Julia session. A second LCPG run in the same session can
therefore differ slightly from a first run. To reproduce a table row exactly,
use a fresh session per run, as `run_qcqp.jl` does.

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
feasibility by construction. ISFD runs the acceptance test (5b) with a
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
