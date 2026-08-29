#!/usr/bin/env python3
"""Aggregate per-problem CUTEst cells into the paper's benchmark table.

Reads results/cutest/raw_{REST}_{ARM}/*.csv (written by run_cutest.sbatch)
and prints, per variant, the number of successes over the problems attempted.

Usage: python3 scripts/cutest/aggregate.py [results/cutest]
"""
import csv, glob, os, sys

base = sys.argv[1] if len(sys.argv) > 1 else "results/cutest"
rows = []
for d in sorted(glob.glob(os.path.join(base, "raw_*"))):
    variant = os.path.basename(d)[len("raw_"):]
    n = ok = err = 0
    for f in glob.glob(os.path.join(d, "*.csv")):
        with open(f) as fh:
            r = list(csv.DictReader(fh))
        if not r:
            continue
        n += 1
        ok += r[0]["success"] == "true"
        err += r[0]["status"] == "ERROR"
    rows.append((variant, ok, n, err))

if not rows:
    sys.exit(f"no raw_* directories under {base} -- run the SLURM campaign first")
print(f"{'variant':<10} {'success':>8} {'attempted':>10} {'errors':>7}")
for variant, ok, n, err in rows:
    print(f"{variant:<10} {ok:>8} {n:>10} {err:>7}")
