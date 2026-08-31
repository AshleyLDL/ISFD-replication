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

Output layout and column legends: `results/cutest/README.md`.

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
python3 scripts/cutest/make_scatter_split.py          # the two figures
```
