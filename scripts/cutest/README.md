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

Output layout and column legends: `results/cutest/README.md`.
