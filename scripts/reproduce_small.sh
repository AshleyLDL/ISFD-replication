#!/usr/bin/env bash
# Reproduce every non-cluster experiment of the paper in one go:
#   1. Birge-Qi-Wei Fritz-John examples   (~minutes)
#   2. degenerate drinking-water network  (~minutes)
#   3. one QCQP cell, convex n=500 seed 1 (~minutes; needs data/qcqp_instances/)
#   4. one CUTEst anchor problem          (needs a CUTEst installation)
# The full CUTEst campaign (6 x 344 cells) is cluster-scale; see
# scripts/cutest/run_cutest.sbatch and README.md.
set -uo pipefail
cd "$(dirname "$0")/.."

julia --project=scripts scripts/bqw/run_all.jl
julia --project=scripts scripts/bqw/origin_start.jl
julia --project=scripts scripts/waternet/run_all.jl

if [ -f data/qcqp_instances/instances_paper_cvx/inst_n500_k0.mat ]; then
    julia --project=scripts scripts/qcqp/run_qcqp.jl pcvx 500 1 results/qcqp/anchor_pcvx500s1.csv
else
    echo "SKIP qcqp: data/qcqp_instances/ not populated (see data/README.md)"
fi

if julia --project=scripts -e 'using CUTEst' 2>/dev/null; then
    ARM=fo julia --project=scripts scripts/cutest/run_cutest.jl READING6 PG results/cutest/anchor_READING6.csv
    echo "expected: success=true iterations=808 kkt=9.943276e-05"
else
    echo "SKIP cutest anchor: CUTEst not available on this machine"
fi
