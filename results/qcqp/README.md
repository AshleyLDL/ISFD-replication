# QCQP results: which setting is which

Two instance settings:

| | **paper setting** | **code setting** |
|---|---|---|
| instances follow | the *text* of [Boob2025], Section 8.1 | the *code* of [Boob2025] (obtained on request) |
| `setting` value in the CSVs | `pcvx`, `pncvx` (p = paper) | `cvx`, `ncvx` |
| m (constraints) | 10 convex / 10 nonconvex | 9 convex / 10 nonconvex |
| D diagonal | U[0, 100] convex / U[0, 100] nonconvex | U[0.001, 100] convex / U[1, 1000] nonconvex |
| per-instance cells | `cells_paper/` | `cells_code/` |
| LCPG stepsize check | `lmax_check_paper.csv` | `lmax_check_code.csv` |
| role | behind the paper's two QCQP tables | side-by-side comparability with the numbers printed in [Boob2025] |

## How the instances are generated

Common construction (both settings, per [Boob2025], Section 8.1): for each
of the m quadratic components, `Q_i = A' * diag(D) * A` with `A` sparse of
density 0.01 and nonzeros U[0,1], linear terms `b_i = randn + 10`, right-hand
sides `c_i = -10`, and the ball constraint `||x|| <= sqrt(20)`. The
nonconvex variant builds `P_i` the same way and sets `Q_i = P_i - 10 I` on
the objective and the general constraints (ball unshifted). Grid: n in
{500, 1000, 2000, 3000, 4000}, 5 seeds each.

The two settings differ only in the parameters shown in the table: the
code of [Boob2025] uses m = 9 for the convex variant and different D ranges than the
printed text. The paper-setting instances are regenerated bit-exactly by
`scripts/qcqp/dump_paper_exact_instances.py` (numpy seed 111 re-seeded per
dimension). The code-setting instances come from the generator of [Boob2025],
which is not publicly released (obtained on request). See `data/README.md` for the `.mat` layout.

## Files

Each `cell_<setting>_n<N>_s<SEED>.csv` is one instance: two rows (ISMFD and
LCPG on the same instance) with final objective, the shared fixed-point KKT
residual, iterations, wall time, and pass/fail at the 1e-4 stopping
criterion.

Aggregates over the cells:

* `tables.tex` — the paper's two QCQP tables, built from `cells_paper/` by
  `scripts/qcqp/make_tables.py` (`--code` builds the code-setting version).
* `qcqp_summary.csv` — per-(setting, n) means over the five seeds, all four
  settings in one file.
* `lmax_check_*.csv` — one row per instance matrix: LCPG's step sizes need
  the gradient Lipschitz constant `L_i = ||Q_i||_2` of each component,
  which the code of [Boob2025] estimates with ARPACK. These files compare every estimate against the
  exact spectral norm (`scripts/qcqp/check_lmax.jl`). Worst relative gap
  across all matrices: about 5e-10, so LCPG's step sizes were sound.

Comparison setup (stopping criterion, feasibility tolerance, LCPG
translation): `scripts/qcqp/README.md`.
