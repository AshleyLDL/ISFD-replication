#!/usr/bin/env python3
"""Plot multiplier trajectories for the BQW-example comparison.

Top row:    KKT-style multiplier norm ||u/u0||_inf per iteration (log scale).
Bottom row: Fritz-John objective multiplier (tau = u0 / lambda0) for the two
            FJ methods -- tau -> 0 certifies convergence to an FJ-not-KKT point.

Reads results/bqw/trajectories.csv (written by scripts/bqw/run_all.jl) and
writes results/bqw/fig_multipliers.png.

Usage: python3 scripts/bqw/plot_results.py
"""
import csv
import math
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).parent
ROOT = HERE.parent.parent
SRC = ROOT / "results" / "bqw" / "trajectories.csv"

STYLE = {
    "BQW":               dict(color="tab:blue",   lw=2),
    "ISMFD":             dict(color="tab:green",  lw=2),
    "Ipopt w/o perturb": dict(color="tab:red",    lw=1.5, ls="--"),
    "Ipopt w/ perturb":  dict(color="tab:orange", lw=1.5, ls=":"),
}
ORDER = list(STYLE)

# data[problem][solver] = (iters, y_kkt, tau_fj)
data = defaultdict(lambda: defaultdict(lambda: ([], [], [])))
with open(SRC) as fh:
    for r in csv.DictReader(fh):
        it, yk, tau = data[r["problem"]][r["solver"]]
        it.append(int(r["iter"]))
        yk.append(float(r["y_kkt"]))
        tau.append(float(r["tau_fj"]))

pos = lambda v: v if (math.isfinite(v) and v > 0) else float("nan")

fig, axes = plt.subplots(2, 2, figsize=(12, 8), sharex="col")
for j, prob in enumerate(["P1", "P2"]):
    sub = data[prob]

    ax = axes[0, j]
    for name in ORDER:
        if name not in sub:
            continue
        it, yk, _ = sub[name]
        ax.plot(it, [pos(v) for v in yk], label=name, **STYLE[name])
    ax.set_yscale("log")
    ax.set_title(f"{prob}: KKT-style multiplier "
                 + ("(no KKT point exists)" if prob == "P1"
                    else "(spurious KKT point at (-1,1,0))"))
    ax.set_ylabel(r"$\|u/u_0\|_\infty$")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)

    ax = axes[1, j]
    for name in ["BQW", "ISMFD"]:
        if name not in sub:
            continue
        it, _, tau = sub[name]
        ax.plot(it, [pos(v) for v in tau], label=name, **STYLE[name])
    ax.set_yscale("log")
    ax.set_ylabel(r"FJ objective multiplier $\tau$ ($u_0$ / $\lambda_0$)")
    ax.set_xlabel("iteration")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3)

axes[0, 0].set_xscale("log")   # P1 runs 2000 iters, log-x reads better
axes[1, 0].set_xscale("log")
fig.suptitle("BQW Examples 1.1/1.2 — multiplier behavior: "
             "BQW Alg. 1 vs ISMFD vs Ipopt")
fig.tight_layout()
out = ROOT / "results" / "bqw" / "fig_multipliers.png"
fig.savefig(out, dpi=150)
print("wrote", out)
