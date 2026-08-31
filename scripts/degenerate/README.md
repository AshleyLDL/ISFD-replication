# Degenerate multiplier families — isolated experiment harness

Does ISMFD survive on problems where MFCQ fails at the solution but a
bounded (Fritz–John) multiplier still exists — and how does Ipopt behave
on the same instances? This harness is fully isolated: it never modifies
the ISMFD algorithm or its published parameters (the solver is constructed
exactly as in `scripts/cutest/run_cutest.jl`, scalar-regularized
formulation — only the
requested tolerance, iteration cap and time limit are experiment inputs).

## Budgets

Per instance: 200,000 iterations and 900 s for the stable-core campaign,
100,000 and 420 s for the breadth test, 20,000 and 90 s for the theorem
check (details and rationale: `results/degenerate/README.md`).

## Families (`families.jl`)

| family | degeneracy at the known solution |
|---|---|
| `product_redundant(q, a)` | equality gradients dependent (q=1) or vanishing (q≥2) — unbounded multiplier set |
| `opposing_inequalities(d)` | feasible set {0}, every active pair (e_i, −e_i) opposes — unbounded polyhedral multiplier set |
| `tangent_circles(r, γ)` | single-point feasible set, opposing circle normals — multiplier ray {(t,t)} |
| `water_network(a, p)` | active bound x3 = 0 with vanishing head-loss gradient — unbounded lineality direction |
| `redundant_equalities(m, pattern)` | m parallel equality rows, rank 1 — multiplier affine subspace |

Head-loss terms are written `sign(t)|t|^p` so that both solvers see the same
smooth-for-t>0 function and Ipopt's default bound relaxation cannot produce
NaN. Every solver consumes the *same* `ADNLPModel` (identical objective,
constraints, bounds, starting point, tolerance).

## Solvers

* **ISMFD** — published CUTEst configuration, scalar-regularized formulation.
  Per-iteration data comes from the solver's existing history
  (`x_trial`, raw and κ-normalized Fritz–John multipliers, λ̄₀).
* **IPOPT / IPOPT_brf0** — via NLPModelsIpopt. `_brf0` sets
  `bound_relax_factor = 0`. Water instances with p < 2 use
  `hessian_approximation = limited-memory`. Trajectories use the
  capped-`max_iter` re-solve extraction (as in `scripts/waternet/recorders.jl`):
  Ipopt is deterministic, so the k-capped solve reproduces its first k steps.

Multiplier sign conventions are *calibrated at runtime* on
`min (x−1)² s.t. x ≤ 0` (unique multiplier y = 2 in L = f + yᵀc) and recorded.

## Logged per iteration (`traj/*.csv`)

* objective
* feasibility norm ‖[max(g,0); h]‖₂
* independently recomputed stationarity residual
  ‖x − Π_box(x − (∇f + Jᵀy))‖∞ (projected-gradient form:
  bound multipliers are absorbed exactly)
* complementarity max|yᵢgᵢ|
* constraint / bound multiplier norms
* ISMFD λ̄₀ (κ-normalized objective multiplier) and KKT-rescaled norm ‖λ/λ₀‖∞
* rank, nullity and positive singular values of the active constraint
  Jacobian (activity tol 1e-6, rank tol 1e-8·σmax)
* empirical feasibility-PL ratio ρ(x) = ‖Jᵀτ₊‖²/‖τ₊‖²
  (bounded below ⇔ error-bound holds, → 0 detects failure)

## Outputs

`results/degenerate/pilot/`: `runs.csv` (one row per run), `traj/` (one file
per run), `validation_report.md` (exact-solution residuals, MFCQ LP,
unbounded-direction LP, PL-ratio laws, water exact solution),
`plots/` + `summary_table.{md,csv}` (only runs with feas ≤ 1e-6 and
independent stationarity ≤ 1e-4).

## Run

```
julia --project=scripts scripts/degenerate/pilot.jl
python3 scripts/degenerate/plots.py
```

The pilot layer documented here is exploratory development history. The
stable-core suite it led to backs the paper's appendix theorem and its
"sixty degenerate test problems" remark — start at
results/degenerate/README.md.
