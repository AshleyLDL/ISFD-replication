#!/usr/bin/env python3
"""Aggregate the QCQP instance cells into the paper's comparison tables.

Reads results/qcqp/cells_code/*.csv (settings cvx/ncvx) and
results/qcqp/cells_paper/*.csv (paper tables, settings pcvx/pncvx),
both at the shared 1e-4 residual with identical Clarabel tolerances; writes
results/qcqp/qcqp_summary.csv plus a printed per-(setting, n) table.

Usage: python3 scripts/qcqp/aggregate.py [results/qcqp]
"""
import csv, glob, os, sys
from collections import defaultdict

base = sys.argv[1] if len(sys.argv) > 1 else "results/qcqp"
key = lambda r: (r["setting"], int(r["n"]), int(r["seed"]))
# Result files produced before the method was renamed label it ISMFD. Read both names as ISFD.
method = lambda r: "ISFD" if r["method"] == "ISMFD" else r["method"]

rows = {}
for f in sorted(glob.glob(os.path.join(base, "cells_code", "*.csv"))
                + glob.glob(os.path.join(base, "cells_paper", "*.csv"))):
    for r in csv.DictReader(open(f)):
        rows.setdefault(key(r), {})[method(r)] = r

if not rows:
    sys.exit(f"no cells under {base} -- run scripts/qcqp/run_qcqp.jl first")

out = os.path.join(base, "qcqp_summary.csv")
with open(out, "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["setting", "n", "seed", "method", "obj", "kkt", "iters",
                "time", "certified"])
    for k in sorted(rows, key=lambda t: (t[0], t[1], t[2])):
        for m in ("ISFD", "LCPG"):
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
      ("ISFD it (solved)", "LCPG it (solved)")))
for (s, n) in sorted(agg):
    line = f"{s:8s}{n:6d}  "
    for m in ("ISFD", "LCPG"):
        v = agg[(s, n)].get(m)
        line += (f"{sum(i for i, _ in v)/len(v):14.1f} ({sum(k <= 1e-4 for _, k in v)}/{len(v)})"
                 if v else f"{'-':>22s}")
    print(line)
print(f"\nwrote {out}")
