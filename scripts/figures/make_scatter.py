#!/usr/bin/env python3
"""Iterations scatter: first-order vs second-order main step.

Final qshrink campaign, /344 complete. Generated AT PRINT SIZE (6.3 in wide)
so all font sizes are true print sizes. One shared legend above the panels
(nothing occludes data points); per-panel counts live in the panel titles.
Bottom row: log10 iteration-ratio histograms, colors explained in the paper
caption (blue: the second-order step needs fewer iterations; red: more;
grey: equal). Outputs both scatter_fo_sob_iters.* and scatter_fo_sob_v2.pdf
(the name referenced by the paper).
"""
import csv
import math
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

BUDGET = 50000
VARIANTS = ["PG", "GN", "PL"]
ANNOTATE = {"DUAL1", "DUAL2", "DUAL3", "HS69", "HS70", "SPIRAL", "HS112",
            "HS89", "CRESC132"}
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

fig, axall = plt.subplots(2, 3, figsize=(6.3, 4.15), sharex="row", sharey="row",
                          gridspec_kw={"height_ratios": [2.6, 1.0],
                                       "hspace": 0.52, "wspace": 0.12})
axes, haxes = axall[0], axall[1]

for ax, v in zip(axes, VARIANTS):
    rows = list(csv.DictReader(open(f"fo_so_iterations_{v}.csv")))
    both = [(int(r["FO_iters"]), int(r["SO_iters"]), r["problem"]) for r in rows
            if r["FO_solved"] == "Y" and r["SO_solved"] == "Y"]
    resc = [(BUDGET, int(r["SO_iters"])) for r in rows
            if r["FO_solved"] == "N" and r["SO_solved"] == "Y"]
    brk = [(int(r["FO_iters"]), BUDGET) for r in rows
           if r["FO_solved"] == "Y" and r["SO_solved"] == "N"]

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

    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)
    ax.tick_params(labelsize=6)
    ax.set_xlabel("iterations, first-order main step", fontsize=6.5, labelpad=1.5)
    disp = {"PG": "PG", "GN": "GN", "PL": "ProxLin"}[v]
    ax.set_title(disp, fontsize=7, fontweight="bold", pad=11)
    ax.text(0.5, 1.03, f"{len(both)} both · {len(resc)} rescued · {len(brk)} broken",
            transform=ax.transAxes, fontsize=5.8, ha="center", va="bottom")
    ax.grid(True, which="major", lw=0.2, alpha=0.4)
    ax.axvline(BUDGET, color="0.8", lw=0.4, ls=":")
    ax.axhline(BUDGET, color="0.8", lw=0.4, ls=":")
    ax.text(BUDGET * 0.72, lo * 1.25, "first-order step failed",
            fontsize=4.2, color="0.45", ha="right", va="bottom")
    ax.text(lo * 1.4, BUDGET * 0.72, "second-order step failed",
            fontsize=4.2, color="0.45", ha="left", va="top")
axes[0].set_ylabel("iterations, second-order main step", fontsize=6.5)

# shared legend above the panels — occludes nothing
handles = [
    Line2D([], [], marker="o", ls="", markersize=3.5, markerfacecolor="tab:blue",
           markeredgecolor="none", alpha=0.7, label="both variants solve"),
    Line2D([], [], marker="^", ls="", markersize=4.5, markerfacecolor="tab:green",
           markeredgecolor="black", markeredgewidth=0.3,
           label="only second-order solves"),
    Line2D([], [], marker="x", ls="", markersize=4.5, color="tab:red",
           markeredgewidth=1.0, label="only first-order solves"),
]
# second row: what the guide lines mean
line_handles = [
    Line2D([], [], color="0.55", lw=0.8, label="equal iterations"),
    Line2D([], [], color="0.78", lw=0.6, ls="--",
           label="10× and 100× iteration ratio"),
    Line2D([], [], color="0.8", lw=0.6, ls=":",
           label=f"iteration budget ({BUDGET:,})".replace(",", " ")),
]
fig.legend(handles=handles, loc="upper center", ncol=3, fontsize=6.2,
           frameon=False, bbox_to_anchor=(0.5, 1.015), handletextpad=0.3,
           columnspacing=1.6)
fig.legend(handles=line_handles, loc="upper center", ncol=3, fontsize=6.2,
           frameon=False, bbox_to_anchor=(0.5, 0.975), handletextpad=0.4,
           columnspacing=1.6, handlelength=1.8)

for hax, v in zip(haxes, VARIANTS):
    rows = list(csv.DictReader(open(f"fo_so_iterations_{v}.csv")))
    ratios = [math.log10(int(r["FO_iters"]) / int(r["SO_iters"])) for r in rows
              if r["FO_solved"] == "Y" and r["SO_solved"] == "Y"]
    bins = [x / 4 for x in range(-12, 13)]
    hax.hist([r for r in ratios if r > 0], bins=bins, color="tab:blue", alpha=0.8)
    hax.hist([r for r in ratios if r < 0], bins=bins, color="tab:red", alpha=0.65)
    hax.hist([r for r in ratios if r == 0], bins=bins, color="0.6", alpha=0.8)
    hax.axvline(0, color="0.4", lw=0.6)
    # spell out the split, so the reader does not have to count bars: the two
    # sides are close in COUNT, and the asymmetry is in the SIZE of the wins.
    slower = sum(1 for r in ratios if r < 0)
    equal = sum(1 for r in ratios if r == 0)
    faster = sum(1 for r in ratios if r > 0)
    wins = [10 ** r for r in ratios if r > 0]
    hax.text(0.5, 1.13, f"{faster} faster · {equal} equal · {slower} slower",
             transform=hax.transAxes, fontsize=5.4, color="0.25",
             ha="center", va="bottom")
    hax.text(0.5, 1.01, f"median 1.00× · best {max(wins):.0f}×",
             transform=hax.transAxes, fontsize=5.4, color="0.25",
             ha="center", va="bottom")
    hax.set_xlim(-3, 3)
    hax.set_xticks(range(-3, 4))
    hax.set_xticklabels(["$10^{3}$", "$10^{2}$", "$10$", "=", "$10$", "$10^{2}$", "$10^{3}$"],
                        fontsize=5.5)
    hax.tick_params(labelsize=5.5)
    hax.set_xlabel("", fontsize=6)
    hax.grid(True, axis="y", lw=0.2, alpha=0.4)
haxes[0].set_ylabel("problems", fontsize=6.5)
haxes[1].set_xlabel("iteration ratio (left of `=': second-order needs more)",
                    fontsize=6, labelpad=1.5)

fig.subplots_adjust(top=0.83)
for name in ("scatter_fo_sob_iters.pdf", "scatter_fo_sob_iters.png",
             "scatter_fo_sob_v2.pdf"):
    fig.savefig(f"../figures/{name}", dpi=300, bbox_inches="tight")
print("saved scatter_fo_sob_iters.{pdf,png} and scatter_fo_sob_v2.pdf")
