#!/usr/bin/env python3
"""Terminal exact-distance magnitudes of the runs lost under the
dist-certified rerun. Print-size figure (6.3 in wide)."""
import csv
import math
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

rows = list(csv.DictReader(open("lost_pairs.csv")))
COLORS = {"PG": "tab:blue", "GN": "tab:orange", "PL": "tab:green"}
NAME = {"PG": "PG", "GN": "GN", "PL": "ProxLin"}

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(6.3, 2.9),
                               gridspec_kw={"wspace": 0.32})
ticks = [-4, -2, 0, 2, 4, 6]
ticklabels = ["$10^{-4}$", "$10^{-2}$", "$1$", "$10^{2}$", "$10^{4}$", "$10^{6}$"]

# left: stacked histogram of terminal distances (log10 positions)
data = [[math.log10(float(r["terminal_dist"])) for r in rows if r["arm"].startswith(v)]
        for v in ["PG", "GN", "PL"]]
bins = [x / 2 for x in range(-9, 14)]
ax1.hist(data, bins=bins, stacked=True,
         color=[COLORS["PG"], COLORS["GN"], COLORS["PL"]],
         label=[NAME["PG"], NAME["GN"], NAME["PL"]],
         edgecolor="white", linewidth=0.3)
ax1.axvline(-4, color="red", lw=1.0, ls="--")
ax1.annotate("tolerance $10^{-4}$", xy=(-4, 95), xytext=(-3.4, 118),
             fontsize=7, color="red",
             arrowprops=dict(arrowstyle="->", color="red", lw=0.8))
ax1.annotate("smallest: $2.8\\times10^{-3}$\n($28\\times$ tolerance)",
             xy=(-2.56, 6), xytext=(-3.9, 55), fontsize=6.5, color="0.25",
             arrowprops=dict(arrowstyle="->", color="0.4", lw=0.7))
ax1.set_xticks(ticks)
ax1.set_xticklabels(ticklabels, fontsize=7.5)
ax1.tick_params(axis="y", labelsize=7.5)
ax1.set_xlabel("exact distance at termination", fontsize=8)
ax1.set_ylabel("lost (problem, variant) pairs", fontsize=8)
ax1.legend(fontsize=7.5, loc="upper right", framealpha=0.9)
ax1.grid(alpha=0.3, lw=0.3, axis="y")
ax1.set_xlim(-4.6, 6.6)

# right: ECDFs, nearly coincident across all six variants
for arm in ["PGfo", "GNfo", "PLfo", "PGsob", "GNsob", "PLsob"]:
    xs = sorted(math.log10(float(r["terminal_dist"])) for r in rows if r["arm"] == arm)
    ys = [(i + 1) / len(xs) for i in range(len(xs))]
    v = arm[:2]
    ax2.step(xs, ys, where="post", color=COLORS[v], lw=1.0,
             ls="-" if arm.endswith("fo") else "--")
ax2.axvline(-4, color="red", lw=1.0, ls="--")
ax2.set_xticks(ticks)
ax2.set_xticklabels(ticklabels, fontsize=7.5)
ax2.tick_params(axis="y", labelsize=7.5)
ax2.set_xlabel("exact distance at termination", fontsize=8)
ax2.set_ylabel("fraction of lost pairs", fontsize=8)
ax2.set_xlim(-4.6, 6.6)
ax2.grid(alpha=0.3, lw=0.3)
handles = [plt.Line2D([], [], color=COLORS[v], lw=1.2, label=NAME[v])
           for v in ["PG", "GN", "PL"]]
handles += [plt.Line2D([], [], color="0.4", lw=1.0, ls="-", label="scalar step"),
            plt.Line2D([], [], color="0.4", lw=1.0, ls="--", label="curvature")]
ax2.legend(handles=handles, fontsize=6.8, loc="lower right", ncol=1,
           framealpha=0.9, handlelength=1.6)
ax2.set_title("all six variants nearly coincide", fontsize=8)

fig.tight_layout()
for ext in ("png", "pdf"):
    fig.savefig(f"../figures/dist_lost_residuals.{ext}", dpi=300, bbox_inches="tight")
print("saved dist_lost_residuals.{png,pdf}")
