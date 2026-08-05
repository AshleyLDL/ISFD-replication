# Data

## `tasks_cutest_344.txt`

The 344 CUTEst problem names used in the benchmark (equality-constrained
selection described in the paper). `scripts/cutest/run_cutest.sbatch` maps
SLURM array indices 1–344 to lines of this file.

## `qcqp_instances/`

The QCQP instances used in the convex/nonconvex comparison tables, generated
following Boob, Deng and Lan (Section 8.1) and stored as MATLAB `.mat` files:

```
instances_boob/       convex:    inst_n{500,1000,2000,3000,4000}_k{0..4}.mat
instances_boob_ncvx/  nonconvex: same grid
```

Each file holds `m` (number of constraints), `Q0..Qm` (quadratic terms),
`b` ((m+1)×n matrix of linear terms, row i+1 = constraint i), and `c`
(constraint right-hand sides). Seed `SEED` in `scripts/qcqp/run_qcqp.jl`
maps to file suffix `k{SEED-1}`. Total size ≈ 9 GB; if you received a
distribution without this directory, regenerate the instances per the paper's
description or contact the authors.
