#!/usr/bin/env python3
"""Aggregate the QCQP instance cells into the paper's comparison tables.

Reads results/qcqp/cells/*.csv (ISMFD and LCPG at the shared tolerance, from
scripts/qcqp/run_qcqp.jl) and, if present, results/qcqp/lcpg_subtol/*.csv
(LCPG at the tightened subproblem tolerance, from run_qcqp_subtol.jl), and
writes results/qcqp/qcqp_summary.csv plus a printed table.

Usage: python3 scripts/qcqp/aggregate.py [results/qcqp]
"""
import csv, glob, os, sys
from collections import defaultdict

base = sys.argv[1] if len(sys.argv) > 1 else "results/qcqp"
key = lambda r: (r["setting"], int(r["n"]), int(r["seed"]))

rows = {}
for f in sorted(glob.glob(os.path.join(base, "cells", "*.csv"))):
    for r in csv.DictReader(open(f)):
        rows.setdefault(key(r), {})[r["method"]] = r
for f in sorted(glob.glob(os.path.join(base, "lcpg_subtol", "*.csv"))):
    for r in csv.DictReader(open(f)):
        rows.setdefault(key(r), {})["LCPG_subtol"] = r

if not rows:
    sys.exit(f"no cells under {base}/cells — run scripts/qcqp/run_qcqp.jl first")

out = os.path.join(base, "qcqp_summary.csv")
with open(out, "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["setting", "n", "seed", "method", "obj", "kkt", "iters",
                "time", "certified"])
    for k in sorted(rows, key=lambda t: (t[0], t[1], t[2])):
        for m in ("ISMFD", "LCPG", "LCPG_subtol"):
            r = rows[k].get(m)
            if r is None:
                continue
            w.writerow([r["setting"], r["n"], r["seed"], m, r["obj"], r["kkt"],
                        r["iters"], r.get("time", ""),
                        r.get("certified", float(r["kkt"]) <= 1e-4)])

# per-(setting, n) means over seeds, the shape of the paper tables
agg = defaultdict(lambda: defaultdict(list))
for k, per in rows.items():
    for m, r in per.items():
        agg[(k[0], k[1])][m].append((int(r["iters"]), float(r["kkt"])))
print(f"{'setting':8s}{'n':>6s}  " + "".join(f"{m:>22s}" for m in
      ("ISMFD it (solved)", "LCPG it (solved)", "LCPG-subtol it (solved)")))
for (s, n) in sorted(agg):
    line = f"{s:8s}{n:6d}  "
    for m in ("ISMFD", "LCPG", "LCPG_subtol"):
        v = agg[(s, n)].get(m)
        line += (f"{sum(i for i, _ in v)/len(v):14.1f} ({sum(k <= 1e-4 for _, k in v)}/{len(v)})"
                 if v else f"{'-':>22s}")
    print(line)
print(f"\nwrote {out}")
