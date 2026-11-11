# CUTEst benchmark results: how to read these files

## `raw_{PG,GN,PL}_{scalar,curvature}/` — the campaign cells

Six directories, one per (reduction scheme × formulation) arm, each with
344 per-problem CSVs exactly as the cluster jobs wrote them ("raw" =
never edited, never regenerated locally). Directory tokens: `PG` =
proximal gradient, `GN` = regularized Gauss–Newton, `PL` = the paper's
ProxLin; `scalar` = the scalar-regularized formulation, `curvature` = the
curvature-enhanced variant.

Each cell is one row:

| column | meaning |
|---|---|
| `problem` | CUTEst problem name |
| `variant` | the campaign's run token (`PG-fo` = PG scalar, `PG-sob` = PG curvature, and so on) |
| `success` | `true` iff KKT residual ≤ 1e-4 and infeasibility ≤ 1e-5 at termination |
| `status` | solver termination status |
| `iterations` | outer iterations used |
| `time` | wall time in seconds (convention and hardware: `scripts/cutest/README.md`) |
| `kkt` | final KKT residual |
| `infeas` | final infeasibility $`\Vert[(c_{\mathcal I})_+ ; c_{\mathcal E}]\Vert_2`$ |
| `f` | final objective value |

`python3 scripts/cutest/aggregate.py` prints the per-arm success counts —
the paper's benchmark table, pinned in `results/README.md` and in CI.

## `scalar_vs_curvature_iterations_{PG,GN,PL}.csv` — figure inputs

A per-problem join of the two formulations of one reduction scheme,
rebuilt from the raw cells by
`python3 scripts/cutest/build_iteration_comparison.py`:

| column | meaning |
|---|---|
| `arm` | reduction scheme (`PG`, `GN`, `PL`) |
| `problem` | CUTEst problem name |
| `scalar_iters`, `scalar_solved` | iterations and Y/N verdict of the scalar-regularized run |
| `curvature_iters`, `curvature_solved` | the same for the curvature-enhanced run |
| `speedup_scalar_over_curvature` | scalar iterations ÷ curvature iterations, blank unless both runs solved |

## `figures/` — the paper's figure and a supplementary one

`scatter_scalar_vs_curvature.pdf` is the paper's CUTEst figure.
`iteration_ratio_histograms.pdf` is supplementary and not in the paper. Both
are regenerated from the CSVs above by
`python3 scripts/cutest/make_scatter_split.py`.

Platform and reproducibility caveats (TIME_LIMIT cells, last-digit
differences of the curvature arms across CPU generations, the one
node-sensitive cell DIXCHLNG): see the `cutest/` section of
`results/README.md`.
