# QCQP comparison: ISFD vs LCPG

| script | role |
|---|---|
| `run_qcqp.jl` | solve one instance: ISFD and LCPG on the same `.mat` instance → one two-row cell CSV |
| `qcqp_lib.jl` | the shared library, loaded by the other Julia scripts and not run directly: the shared KKT proximal residual (`shared_residual`), the problem model ISFD solves (`QCQPModel`), LCPG (`lcpg_clarabel`), the warm-up, and `run_cell`, which runs both methods on one instance |
| `dump_paper_exact_instances.py` | generate the instances (see `data/README.md`) |
| `make_tables.py` | `results/qcqp/cells_paper/` → `results/qcqp/tables.tex` |
| `custom_stopping_example.jl` | run one instance with the paper's stopping rule and with a rule of your choice (see "Trying another stopping rule") |
| `requirements.txt` | pinned numpy and scipy for `dump_paper_exact_instances.py` |

ISFD itself is not implemented in this folder. `run_qcqp.jl` calls
`run_cell`, which builds an `ISFDSolver` from the `src/` package (the same
solver as the other experiments) and runs LCPG on the same loaded instance.
LCPG is `lcpg_clarabel` in `qcqp_lib.jl`, a Julia translation of the Python
reference implementation of [Boob2025], obtained on request. Both returned
points are graded with the same `shared_residual`.

**Stopping**: both methods stop when the shared KKT proximal residual is
at most 1e-4 and the constraint violation at most 1e-5, as in the other two
experiments. LCPG also exits when its relative step is at most 1e-9. Each
method runs at most 1000 iterations (the optional MAXIT argument), and both
solve their Clarabel subproblems at tolerance 1e-10. The reference
implementation of [Boob2025] stops on max(relative step, |Δψ|) ≤ tol = 1e-4
within the same 1000-iteration cap, so the threshold and the cap are theirs,
applied here to the shared residual.

**Reduction routine**: PG (`ProximalGradientSolver`).

**Solver parameters**: `M_lower = 0.1`, `beta = 1e-3` and `theta = 500`, as
in the other experiments. `psi0 = alpha*||x||_1` is the l1 term of the
objective, with alpha = 1. `feas_slack = 1e-7` is the solver default. The
drinking-water runs use it too, and only CUTEst sets 0.

**Feasibility**: both methods start at the strictly feasible point x0 = 0.
LCPG keeps its iterates feasible by construction. ISFD's feasibility
acceptance test accepts c_i(x+d) ≤ c_i(x)⁺ + `feas_slack`, which absorbs the
subproblem solver's solution error on these unscaled quadratic constraints.

**Lipschitz constants**: LCPG's step sizes use L_i = ||Q_i||_2, estimated
with ARPACK as in the code of [Boob2025].

**Warm-up**: both solvers run once on a tiny instance before the timed run,
so no reported time includes Julia's first-call compilation.

**Objective constant**: reported objectives omit the constant -10 that the
instance files store in the objective row, so they match the objective as
the paper writes it. The constant shifts every objective equally and changes
no iterate.

## Running

Generate the instances first, see `data/README.md`. Then, from the
repository root, one cell:

```
julia --project=scripts scripts/qcqp/run_qcqp.jl pcvx 500 1 results/qcqp/cells_paper/cell_pcvx_n500_s1.csv
```

The arguments are SETTING (`pcvx` convex, `pncvx` nonconvex), N, SEED, the
output file and an optional MAXIT (default 1000). The paper's table runs the
grid {pcvx, pncvx} × n in {500, 1000, 2000, 3000, 4000} × seeds 1..5. Then:

```
python3 scripts/qcqp/make_tables.py > results/qcqp/tables.tex
```

## Trying another stopping rule

The table uses the stopping rule of the paper: a method stops once
r_prox(x, 1, λ̂) ≤ 1e-4 and ‖c⁺(x)‖₂ ≤ 1e-5. To try a different rule, pass a
function to `run_cell` as `stop_callback`. The function replaces the paper's
rule for both methods and the run stops when it returns `true`. Without it,
both methods use their own rule (the `native_stop` field below), exactly as
in the table.

After every iteration, both methods call the function with the same NamedTuple:

| Field | Meaning |
|---|---|
| `method` | `"ISFD"` or `"LCPG"` |
| `iter` | iteration count |
| `x` | current point |
| `lambda` | inequality multipliers (for ISFD, bar λ_I / bar λ_0) |
| `kkt`, `R1`, `comp` | `shared_residual` at (`x`, `lambda`): the residual r_prox and its stationarity and complementarity parts |
| `feas` | ‖c⁺(x)‖₂ |
| `obj` | objective value, without the constant |
| `native_stop` | whether the method's own stopping rule would stop at this iteration: for ISFD the paper's rule, for LCPG the same residual and feasibility test plus its stagnation exit |
| `boob_resi` | LCPG only: the quantity of the native stopping rule of [Boob2025] |

Examples:

```julia
include("scripts/qcqp/qcqp_lib.jl")
run_cell(Q, b, c, 1.0; stop_callback = st -> st.kkt <= 1e-6 && st.feas <= 1e-5)   # tighter residual
run_cell(Q, b, c, 1.0; stop_callback = st -> st.native_stop || st.iter >= 200)      # each method's own rule, at most 200 iterations
run_cell(Q, b, c, 1.0; stop_callback = st -> st.method == "LCPG" ? st.boob_resi <= 1e-4 : st.native_stop)
```

`custom_stopping_example.jl` runs one instance with the paper's rule and with
a rule of your choice and prints both results:

```
julia --project=scripts scripts/qcqp/custom_stopping_example.jl pcvx 500 1
```

To reproduce a cell's iterations, objectives and residuals exactly, run each
cell in a fresh Julia session, as `run_qcqp.jl` does.
