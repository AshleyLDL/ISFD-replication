#!/usr/bin/env python3
"""Rebuild results/cutest/fo_so_iterations_{PG,GN,PL}.csv from the raw cells.

Pairs each problem's first-order (fo) and second-order (sob) main step cell
and writes the per-problem iteration comparison consumed by
scripts/figures/make_scatter_split.py.

Usage: python3 scripts/cutest/build_fo_so_csv.py [results/cutest]
"""
import csv, glob, os, sys

base = sys.argv[1] if len(sys.argv) > 1 else "results/cutest"

for arm in ("PG", "GN", "PL"):
    cells = {}
    for order in ("fo", "sob"):
        d = os.path.join(base, f"raw_{arm}_{order}")
        for f in glob.glob(os.path.join(d, "*.csv")):
            rows = list(csv.DictReader(open(f)))
            if not rows:
                continue
            r = rows[0]
            cells.setdefault(r["problem"], {})[order] = (
                int(r["iterations"]), r["success"] == "true")
    out = os.path.join(base, f"fo_so_iterations_{arm}.csv")
    n = 0
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["arm", "problem", "FO_iters", "FO_solved",
                    "SO_iters", "SO_solved", "speedup_FO_over_SO"])
        for p in sorted(cells):
            c = cells[p]
            if "fo" not in c or "sob" not in c:
                print(f"  skip {arm}/{p}: missing {'fo' if 'fo' not in c else 'sob'} cell")
                continue
            fi, fs = c["fo"]
            si, ss = c["sob"]
            # speedup only where both variants solved (blank otherwise, as in
            # the original file)
            sp = f"{fi / si:.2f}" if (fs and ss and si > 0) else ""
            w.writerow([arm, p, fi, "Y" if fs else "N",
                        si, "Y" if ss else "N", sp])
            n += 1
    print(f"{out}: {n} problems")
