#!/usr/bin/env python3
"""Pilot plots for the degenerate-multiplier experiment.

Reads results/degenerate/pilot/{runs.csv, traj/*.csv} and writes the five
requested outputs into results/degenerate/pilot/plots/:
  1. mult_vs_tol.png          multiplier norm vs requested tolerance
  2. lambda0_terminal_min.png terminal and minimum ISMFD objective multiplier
  3. mult_vs_feas.png         multiplier norm vs feasibility residual (trajectories)
  4. family_boxplots.png      per-family boxplots over starting points
  5. summary_table.md/.csv    runs passing common feasibility+stationarity gates
"""
import glob
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "..", "results", "degenerate", "pilot")
PLOTS = os.path.join(OUT, "plots")
os.makedirs(PLOTS, exist_ok=True)

FEAS_GATE = 1e-6   # common gates for the summary table
STAT_GATE = 1e-4

runs = pd.read_csv(os.path.join(OUT, "runs.csv"))
# Multiplier norm in the KKT currency, matching the paper's drinking-water
# table: ISMFD reports ||lambda/lambda0|| (kkt_rescaled_norm); Ipopt reports
# max over constraint and bound multipliers.
runs["mult"] = np.where(
    runs.solver == "ISMFD", runs.kkt_rescaled_norm,
    runs[["cons_mult_norm", "bound_mult_norm"]].max(axis=1, skipna=True))
FAMS = sorted(runs["family"].unique())
SOLVERS = ["ISMFD", "IPOPT", "IPOPT_brf0"]
COL = {"ISMFD": "tab:blue", "IPOPT": "tab:red", "IPOPT_brf0": "tab:orange"}
MRK = {"ISMFD": "o", "IPOPT": "s", "IPOPT_brf0": "^"}

def logsafe(v):
    v = np.asarray(v, dtype=float)
    return np.clip(v, 1e-16, 1e16)

# ---- 1. multiplier norm vs requested tolerance -----------------------------
fig, axes = plt.subplots(1, len(FAMS), figsize=(3.1 * len(FAMS), 3.4),
                         sharey=True)
for ax, fam in zip(np.atleast_1d(axes), FAMS):
    sub = runs[runs.family == fam]
    for sv in SOLVERS:
        s = sub[sub.solver == sv]
        g = s.groupby("tol")["mult"].median()
        ax.plot(g.index, logsafe(g.values), MRK[sv] + "-", color=COL[sv],
                label=sv, ms=5)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_title(fam.replace("_", " "), fontsize=9)
    ax.set_xlabel("requested tol")
np.atleast_1d(axes)[0].set_ylabel("multiplier norm (inf)")
np.atleast_1d(axes)[0].legend(fontsize=7)
fig.suptitle("Multiplier norm vs requested tolerance (median over starts)")
fig.tight_layout()
fig.savefig(os.path.join(PLOTS, "mult_vs_tol.png"), dpi=160)

# ---- 2. terminal and minimum ISMFD objective multiplier --------------------
ism = runs[runs.solver == "ISMFD"].reset_index(drop=True)
fig, ax = plt.subplots(figsize=(0.65 * len(ism) + 2.5, 3.8))
xs = np.arange(len(ism))
ax.scatter(xs, logsafe(ism["lambda0_bar_terminal"]), marker="o",
           color="tab:blue", label="terminal $\\bar\\lambda_0$")
ax.scatter(xs, logsafe(ism["lambda0_bar_min"]), marker="v",
           color="tab:purple", label="minimum $\\bar\\lambda_0$")
ax.set_yscale("log")
ax.set_xticks(xs)
ax.set_xticklabels([f"{r.family[:12]}\n{r.params},s{r.start_id},{r.tol:.0e}"
                    for r in ism.itertuples()], fontsize=5, rotation=90)
ax.set_ylabel("normalized objective multiplier $\\bar\\lambda_0$")
ax.axhline(1e-8, color="gray", ls=":", lw=0.8)
ax.legend(fontsize=8)
ax.set_title("ISMFD objective multiplier per run")
fig.tight_layout()
fig.savefig(os.path.join(PLOTS, "lambda0_terminal_min.png"), dpi=160)

# ---- 3. multiplier norm vs feasibility residual (trajectories) -------------
fig, axes = plt.subplots(1, len(FAMS), figsize=(3.1 * len(FAMS), 3.4),
                         sharey=True)
for ax, fam in zip(np.atleast_1d(axes), FAMS):
    for f in sorted(glob.glob(os.path.join(OUT, "traj", fam + "_*.csv"))):
        sv = next((s for s in ("IPOPT_brf0", "IPOPT", "ISMFD")
                   if "_" + s + "_" in f), None)
        if sv is None:
            continue
        t = pd.read_csv(f)
        m = (t["kkt_rescaled_norm"] if sv == "ISMFD"
             else t[["cons_mult_norm", "bound_mult_norm"]].max(axis=1, skipna=True))
        ax.plot(logsafe(t["feas"]), logsafe(m), "-", color=COL[sv],
                alpha=0.45, lw=0.9)
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_title(fam.replace("_", " "), fontsize=9)
    ax.set_xlabel("feasibility norm")
np.atleast_1d(axes)[0].set_ylabel("multiplier norm (inf)")
handles = [plt.Line2D([0], [0], color=COL[s], label=s) for s in SOLVERS]
np.atleast_1d(axes)[0].legend(handles=handles, fontsize=7)
fig.suptitle("Multiplier norm vs feasibility residual along trajectories")
fig.tight_layout()
fig.savefig(os.path.join(PLOTS, "mult_vs_feas.png"), dpi=160)

# ---- 4. per-family boxplots over starting points ---------------------------
fig, ax = plt.subplots(figsize=(2.0 * len(FAMS) + 2, 4.2))
width = 0.25
for k, sv in enumerate(SOLVERS):
    data, pos = [], []
    for i, fam in enumerate(FAMS):
        vals = runs[(runs.family == fam) & (runs.solver == sv)]["mult"]
        data.append(np.log10(logsafe(vals)))
        pos.append(i + (k - 1) * width)
    bp = ax.boxplot(data, positions=pos, widths=width * 0.9,
                    patch_artist=True, showfliers=True)
    for b in bp["boxes"]:
        b.set_facecolor(COL[sv]); b.set_alpha(0.55)
ax.set_xticks(range(len(FAMS)))
ax.set_xticklabels([f.replace("_", "\n") for f in FAMS], fontsize=8)
ax.set_ylabel("log10 KKT multiplier norm")
ax.set_title("Final multiplier norm over starting points and tolerances")
handles = [plt.Line2D([0], [0], color=COL[s], lw=6, alpha=0.55, label=s)
           for s in SOLVERS]
ax.legend(handles=handles, fontsize=8)
fig.tight_layout()
fig.savefig(os.path.join(PLOTS, "family_boxplots.png"), dpi=160)

# ---- 5. summary table gated on common tolerances ---------------------------
ok = runs[(runs.feas <= FEAS_GATE) & (runs.stat <= STAT_GATE)].copy()
ok["kkt_mult_norm"] = ok["mult"]
cols = ["family", "params", "start_id", "solver", "tol", "status", "iters",
        "feas", "stat", "kkt_mult_norm", "lambda0_bar_terminal"]
ok[cols].to_csv(os.path.join(OUT, "summary_table.csv"), index=False)
with open(os.path.join(OUT, "summary_table.md"), "w") as fh:
    fh.write(f"# Runs satisfying feas <= {FEAS_GATE:g} and independent "
             f"stationarity <= {STAT_GATE:g}\n\n")
    fh.write(f"{len(ok)} of {len(runs)} pilot runs qualify.\n\n")
    fh.write("| " + " | ".join(cols) + " |\n")
    fh.write("|" + "---|" * len(cols) + "\n")
    for r in ok[cols].itertuples(index=False):
        cells = [f"{v:.2e}" if isinstance(v, float) else str(v) for v in r]
        fh.write("| " + " | ".join(cells) + " |\n")

print(f"plots -> {PLOTS}")
print(f"summary: {len(ok)}/{len(runs)} runs pass the common gates")
