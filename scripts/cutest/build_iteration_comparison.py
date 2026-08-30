#!/usr/bin/env python3
"""Rebuild results/cutest/scalar_vs_curvature_iterations_{PG,GN,PL}.csv.

Pairs each problem's scalar-regularized and curvature-enhanced cells and writes the per-problem
iteration comparison consumed by scripts/figures/make_scatter_split.py.

Usage: python3 scripts/cutest/build_iteration_comparison.py [results/cutest]
"""
import csv, glob, os, sys

base = sys.argv[1] if len(sys.argv) > 1 else "results/cutest"

for arm in ("PG", "GN", "PL"):
    cells = {}
    for order in ("scalar", "curvature"):
        d = os.path.join(base, f"raw_{arm}_{order}")
        for f in glob.glob(os.path.join(d, "*.csv")):
            rows = list(csv.DictReader(open(f)))
            if not rows:
                continue
            r = rows[0]
            cells.setdefault(r["problem"], {})[order] = (
                int(r["iterations"]), r["success"] == "true")
    out = os.path.join(base, f"scalar_vs_curvature_iterations_{arm}.csv")
    n = 0
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["arm", "problem", "scalar_iters", "scalar_solved",
                    "curvature_iters", "curvature_solved",
                    "speedup_scalar_over_curvature"])
        for p in sorted(cells):
            c = cells[p]
            if "scalar" not in c or "curvature" not in c:
                print(f"  skip {arm}/{p}: missing cell")
                continue
            fi, fs = c["scalar"]
            si, ss = c["curvature"]
            # speedup only where both variants solved (blank otherwise, as in
            # the original file)
            sp = f"{fi / si:.2f}" if (fs and ss and si > 0) else ""
            w.writerow([arm, p, fi, "Y" if fs else "N",
                        si, "Y" if ss else "N", sp])
            n += 1
    print(f"{out}: {n} problems")
