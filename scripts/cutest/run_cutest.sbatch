#!/bin/bash
# SLURM array template for the CUTEst benchmark. ARM tokens are the
# campaign's frozen run tokens (fo = scalar-regularized formulation,
# sob = curvature-enhanced variant); they are kept so rerun cells match
# the shipped raw data bit-for-bit. Submit once per (REST, ARM) pair, e.g.:
#   REST=PG ARM=fo sbatch --export=ALL,REST=PG,ARM=fo --array=1-344 scripts/cutest/run_cutest.sbatch
# On clusters with a submission cap, split --array into chunks (e.g. 1-40,
# 41-80, ...). Completed cells are skipped, so resubmission is free.
# Add your cluster's accounting flags if required, e.g.:
#   #SBATCH --account=<account>
#   #SBATCH --qos=<qos>
#SBATCH --job-name=ismfd-cutest
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=01:30:00
#SBATCH --output=slurm_logs/cutest_%A_%a.out
#SBATCH --requeue
set -euo pipefail
# make julia available on the compute node (adjust to your cluster)
command -v julia >/dev/null 2>&1 || module load julia
cd "${SLURM_SUBMIT_DIR:-$PWD}"
export OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4
SUFFIX=$([ "$ARM" = "fo" ] && echo scalar || echo curvature)
NAME=$(sed -n "${SLURM_ARRAY_TASK_ID}p" data/tasks_cutest_344.txt)
[ -n "$NAME" ] || exit 0
mkdir -p results/cutest/raw_${REST}_${SUFFIX}
OUT="results/cutest/raw_${REST}_${SUFFIX}/${NAME}.csv"
if [[ -s "$OUT" ]]; then echo exists; exit 0; fi
ARM=$ARM julia --project=scripts scripts/cutest/run_cutest.jl "$NAME" "$REST" "$OUT"
