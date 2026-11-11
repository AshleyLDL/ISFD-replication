# CUTEst benchmark scripts

In pipeline order:

| script | role |
|---|---|
| `select_problems.jl` | reproduce the 344-problem selection frozen in `data/tasks_cutest_344.txt` |
| `problem_metadata.jl` | write `data/cutest_problems.csv` (sizes, constraint counts, initial infeasibility) |
| `run_cutest.jl` | solve one (problem, reduction, formulation) cell → one raw CSV. Reduction `PG`/`GN`/`PL` by argument, formulation by the env var `ARM` — `fo` = scalar-regularized, `sob` = curvature-enhanced (the campaign's frozen run tokens) |
| `run_cutest.sbatch` | SLURM array harness: 344 tasks per (reduction, formulation) arm, task i solves line i of the problem list, output to `results/cutest/raw_*`. Existing cells are skipped, so resubmission is free |
| `aggregate.py` | raw cells → the paper's benchmark table (per-arm success counts) |
| `build_iteration_comparison.py` | join scalar and curvature runs per problem → `scalar_vs_curvature_iterations_{PG,GN,PL}.csv` (figure inputs) |
| `anchors.jl` | re-run two campaign cells (READING6: PG scalar, TRO3X3: ProxLin curvature) to verify your machine reproduces the shipped rows |

**Stopping criterion**: every run stops on the KKT residual at 1e-4; a
cell counts as solved when additionally the final infeasibility is at
most 1e-5.

**Budget per cell**: 50,000 outer iterations and 3600 s of wall time
(the campaign values, also the driver defaults). The inner
feasibility-reduction solvers are capped at 100 steps per invocation.

## Benchmark selection

The benchmark contains 344 CUTEst problems, listed in
`data/tasks_cutest_344.txt`. The selection starts from all twice
continuously differentiable CUTEst problems with an objective, at least
one general constraint, and 1 <= n <= 200 variables (352 candidates in
the pinned mastsif collection). Two screens then remove eight problems:

| problem | exclusion category | note |
|---|---|---|
| LHAIFAM | nonfinite at the CUTEst starting point | constraint values contain a nonfinite entry |
| LIN | nonfinite at the CUTEst starting point | objective and gradient contain nonfinite entries |
| S365 | nonfinite at the CUTEst starting point | constraint Jacobian contains a nonfinite entry |
| S365MOD | nonfinite at the CUTEst starting point | constraint Jacobian contains a nonfinite entry |
| GROUPING | more equalities than non-fixed variables | 125 equalities, 100 non-fixed variables |
| LEWISPOL | more equalities than non-fixed variables | 9 equalities, 6 non-fixed variables |
| NASH | more equalities than non-fixed variables | 24 equalities, 18 non-fixed variables |
| S308NE | more equalities than non-fixed variables | 3 equalities, 2 non-fixed variables |

What the second screen means mathematically: fix the fixed variables at
their prescribed values and view the equality-constraint gradients as
vectors on the subspace of the remaining non-fixed variables. When the
number of equality constraints exceeds the dimension of that subspace,
those gradients cannot all be linearly independent at any point.

This is a numerical benchmark-selection rule. It is not a feasibility
test — a problem can fail the screen and still be feasible — and it is
not a requirement of the convergence theory. The theoretical framework
accommodates dependent or redundant constraint gradients provided the
stated reduction assumptions hold. It does not cover arbitrary
degeneracy.

The rank-deficiency reading two paragraphs above is contemporaneous rather
than a later reconstruction: the original experiment driver, which is not
distributed with this package, applies the same `neq > nfree` screen under
the name `overdetermined_equalities` and introduces it with the comment
"Structural impossibility of full row rank for equality constraints". The
scope disclaimers in the paragraph just above are this package's own
reading and have no such contemporaneous record.

Rerunning `select_problems.jl` against the pinned CUTEst/mastsif
environment reproduces the committed 344-name list exactly.

## Timing and evaluation counts

On the problems solved by both formulations of the same reduction, the
median wall-clock times are:

| reduction | jointly solved problems | median time: scalar / curvature-enhanced |
|---|---|---|
| PG | 254 | 11.3 s / 12.4 s |
| GN | 261 | 25.0 s / 25.6 s |
| ProxLin | 279 | 24.7 s / 25.4 s |

**Timing convention.** The archived `time` field measures the complete
solver call, including all main-step subproblem solves and all
feasibility-reduction work. Each CUTEst cell ran in a separate Julia
process and no warm-up solve was performed before timing, so reported
wall-clock times may include JIT compilation. Capped runs record the
consumed computational budget rather than a time to convergence.

**Evaluation counts.** Per-problem objective, gradient, constraint,
Jacobian, Hessian, subproblem-solve, and reduction-trial counts were not
archived by the campaigns and are therefore not reported.

**Hardware.** The campaign ran on Intel Xeon nodes of the Georgia Tech
PACE Phoenix cluster, with four allocated CPU cores and 8 GB of memory
per CUTEst cell and with `OPENBLAS_NUM_THREADS=4` and
`OMP_NUM_THREADS=4`. Node generation varied across the campaign. Actual
thread utilization and exact CPU models were not recorded, so timing
comparisons are meaningful within a table rather than across machines.

Output layout and column legends: `results/cutest/README.md`. The exact
rules of the experimental ProxLin reduction (trial model, acceptance
tests, backtracking constants, safeguards): `docs/paper_mapping.md`.

## Running

One cell, as a quick sanity check (expected output in the root README):

```
ARM=fo julia --project=scripts scripts/cutest/run_cutest.jl READING6 PG /tmp/r6.csv
```

The full campaign on a SLURM cluster — one submission per (reduction,
formulation) arm, six in total:

```
sbatch --export=ALL,REST=PG,ARM=fo --array=1-344 scripts/cutest/run_cutest.sbatch
```

with `REST` in `{PG, GN, PL}` and `ARM` in `{fo, sob}`. After the campaign:

```
python3 scripts/cutest/aggregate.py                    # benchmark table
python3 scripts/cutest/build_iteration_comparison.py   # figure input CSVs
python3 scripts/cutest/make_scatter_split.py          # the paper's figure and a supplementary one
```
