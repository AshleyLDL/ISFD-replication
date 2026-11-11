#!/usr/bin/env python3
"""Build the paper's CUTEst figure, per-problem iteration scatter panels
(scalar-regularized formulation vs curvature-enhanced variant, one panel per
reduction scheme), and a supplementary figure of iteration-ratio histograms.

Reads  results/cutest/scalar_vs_curvature_iterations_{PG,GN,PL}.csv
Writes results/cutest/figures/ (PDF and PNG).
"""
import csv, math
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

BUDGET = 50000
VARIANTS = ["PG", "GN", "PL"]
DISP = {"PG": "PG", "GN": "GN", "PL": "ProxLin"}
OFF = {
    ("PG", "DUAL3"): (-22, -3), ("PG", "DUAL2"): (3, 2),
    ("PG", "HS112"): (-25, -3), ("PG", "DUAL1"): (3, -3),
    ("PG", "HS70"): (3, 2), ("PG", "SPIRAL"): (-26, -2),
    ("GN", "DUAL2"): (-25, -3), ("GN", "DUAL3"): (2, 5),
    ("GN", "DUAL1"): (3, -3), ("GN", "HS112"): (3, 3),
    ("GN", "HS70"): (3, 2), ("GN", "SPIRAL"): (-26, -2),
    ("PL", "DUAL3"): (-22, -3), ("PL", "DUAL2"): (-4, 5),
    ("PL", "DUAL1"): (3, -3), ("PL", "HS112"): (3, 3),
    ("PL", "HS89"): (-22, -3), ("PL", "CRESC132"): (-33, -3),
    ("PL", "HS70"): (3, 2), ("PL", "SPIRAL"): (-26, -2),
}
ANNOTATE = {"DUAL1", "DUAL2", "DUAL3", "HS69", "HS70", "SPIRAL", "HS112",
            "HS89", "CRESC132"}

def load(v):
    rows = list(csv.DictReader(open(f"results/cutest/scalar_vs_curvature_iterations_{v}.csv")))
    both = [(int(r["scalar_iters"]), int(r["curvature_iters"]), r["problem"]) for r in rows
            if r["scalar_solved"] == "Y" and r["curvature_solved"] == "Y"]
    resc = [(BUDGET, int(r["curvature_iters"])) for r in rows
            if r["scalar_solved"] == "N" and r["curvature_solved"] == "Y"]
    brk = [(int(r["scalar_iters"]), BUDGET) for r in rows
           if r["scalar_solved"] == "Y" and r["curvature_solved"] == "N"]
    return rows, both, resc, brk

# ---------------- Paper figure: scatter panels ----------------
fig, axes = plt.subplots(1, 3, figsize=(6.3, 2.75), sharex=True, sharey=True,
                         gridspec_kw={"wspace": 0.12})
for ax, v in zip(axes, VARIANTS):
    rows, both, resc, brk = load(v)
    lo, hi = 0.8, BUDGET * 1.6
    ax.plot([lo, hi], [lo, hi], color="0.55", lw=0.8, zorder=1)
    for fac in (10, 100):
        ax.plot([lo * fac, hi], [lo, hi / fac], color="0.78", lw=0.5, ls="--", zorder=1)
        ax.plot([lo, hi / fac], [lo * fac, hi], color="0.78", lw=0.5, ls="--", zorder=1)
    ax.set_aspect("equal")
    ax.fill_between([lo, hi], [lo, hi], lo, color="tab:green", alpha=0.05, zorder=0)
    ax.scatter([f for f, s, _ in both], [s for f, s, _ in both], s=6,
               facecolors="tab:blue", edgecolors="none", alpha=0.6, zorder=3)
    ax.scatter([f for f, s in resc], [s for f, s in resc], s=17, marker="^",
               facecolors="tab:green", edgecolors="black", linewidths=0.3, zorder=4)
    ax.scatter([f for f, s in brk], [s for f, s in brk], s=17, marker="x",
               color="tab:red", linewidths=0.9, zorder=4)
    for f, s, p in both:
        if p in ANNOTATE and f / s >= 15:
            ax.annotate(p, (f, s), textcoords="offset points",
                        xytext=OFF.get((v, p), (3, -6)), fontsize=4.6, color="0.25")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(lo, hi); ax.set_ylim(lo, hi)
    ax.tick_params(labelsize=6)
    if v == "GN":
        ax.set_xlabel("iterations of the scalar-regularized formulation",
                      fontsize=6.5, labelpad=1.5)
    ax.set_title(DISP[v], fontsize=7, fontweight="bold", pad=11)
    ax.text(0.5, 1.03, f"{len(both)} both · {len(resc)} rescued · {len(brk)} broken",
            transform=ax.transAxes, fontsize=5.8, ha="center", va="bottom")
    ax.grid(True, which="major", lw=0.2, alpha=0.4)
    ax.axvline(BUDGET, color="0.8", lw=0.4, ls=":")
    ax.axhline(BUDGET, color="0.8", lw=0.4, ls=":")
axes[0].set_ylabel("iterations of the curvature-enhanced variant", fontsize=6.0)
handles = [
    Line2D([], [], marker="o", ls="", markersize=3.5, markerfacecolor="tab:blue",
           markeredgecolor="none", alpha=0.7, label="both formulations solve"),
    Line2D([], [], marker="^", ls="", markersize=4.5, markerfacecolor="tab:green",
           markeredgecolor="black", markeredgewidth=0.3,
           label="only the curvature-enhanced variant solves"),
    Line2D([], [], marker="x", ls="", markersize=4.5, color="tab:red",
           markeredgewidth=1.0, label="only the scalar-regularized formulation solves"),
]
fig.legend(handles=handles, loc="upper center", ncol=3, fontsize=5.6,
           frameon=False, bbox_to_anchor=(0.5, 0.965), handletextpad=0.3,
           columnspacing=1.0)
fig.subplots_adjust(top=0.90)
for name in ("results/cutest/figures/scatter_scalar_vs_curvature.pdf", "results/cutest/figures/scatter_scalar_vs_curvature.png"):
    fig.savefig(name, dpi=300, bbox_inches="tight")
plt.close(fig)

# ---------------- Supplementary figure: ratio histograms ----------------
fig, haxes = plt.subplots(1, 3, figsize=(6.3, 1.55), sharex=True, sharey=True,
                          gridspec_kw={"wspace": 0.12})
for hax, v in zip(haxes, VARIANTS):
    rows, both, _, _ = load(v)
    ratios = [math.log10(f / s) for f, s, _ in both]
    n = len(ratios)
    wpct = 100.0 / n
    bins = [x / 4 for x in range(-12, 13)]
    # disjoint categories, no overlapping bars; extremes clipped into the edge
    # bins so the displayed percentages sum to exactly 100%.
    neg = [max(r, -2.99) for r in ratios if r < 0]
    pos = [min(r, 2.99) for r in ratios if r > 0]
    ties = wpct * sum(1 for r in ratios if r == 0)
    hax.hist(neg, bins=[x for x in bins if x <= 0], weights=[wpct] * len(neg),
             color="tab:red", alpha=0.75)
    hax.hist(pos, bins=[x for x in bins if x >= 0], weights=[wpct] * len(pos),
             color="tab:blue", alpha=0.75)
    hax.bar(0, ties, width=0.16, color="0.45", zorder=3)
    hax.axvline(0, color="0.4", lw=0.6)
    hax.set_xlim(-3, 3)
    hax.set_xticks(range(-3, 4))
    hax.set_xticklabels(["$10^{3}$", "$10^{2}$", "$10$", "=", "$10$", "$10^{2}$", "$10^{3}$"],
                        fontsize=5.5)
    hax.tick_params(labelsize=5.5)
    hax.set_title(DISP[v], fontsize=7, fontweight="bold", pad=3)
    hax.grid(True, axis="y", lw=0.2, alpha=0.4)
haxes[0].set_ylabel("problems solved by both", fontsize=6.0)
from matplotlib.patches import Patch
haxes[2].legend(handles=[
    Patch(color="tab:red", alpha=0.75, label="curvature-enhanced slower"),
    Patch(color="0.45", label="equal iterations"),
    Patch(color="tab:blue", alpha=0.75, label="curvature-enhanced faster")],
    fontsize=4.8, frameon=False, loc="upper right", handlelength=1.0,
    handletextpad=0.4, borderaxespad=0.2)
from matplotlib.ticker import PercentFormatter
for hax in haxes:
    hax.yaxis.set_major_formatter(PercentFormatter(decimals=0))
haxes[1].set_xlabel("iteration ratio (left of `=': curvature-enhanced needs more)",
                    fontsize=6, labelpad=1.5)
for name in ("results/cutest/figures/iteration_ratio_histograms.pdf", "results/cutest/figures/iteration_ratio_histograms.png"):
    fig.savefig(name, dpi=300, bbox_inches="tight")
print("saved both split figures")
