# BQW Examples 1.1/1.2 — multiplier behavior comparison

Compares **BQW Algorithm 1** (Birge, Qi and Wei, Appl. Math. Optim. 41 (2000)
309–330; `Birge2000` in `docs/references.bib` — no public code exists, so it is
implemented here in `bqw.jl`),
**ISMFD**, and **Ipopt** (w/ and w/o bound relaxation) on the paper's two
FJ-not-KKT examples:

- **P1** (Ex 1.1): unique solution = unique FJ point (0,0,0); **no KKT point
  exists anywhere**.
- **P2** (Ex 1.2): unique solution (0,0,0) is FJ-not-KKT, but it is an
  **isolated feasible point** — the rest of the feasible set is the branch
  {x₂ ≥ 1, −x₂⁵ ≤ x₁ ≤ −(x₂²+x₃²)}, whose minimizer is the KKT point
  (−1,1,0), f₀ = 2. No feasible-descent or interior-point method started on
  the branch can reach (0,0,0).

## Running

```
julia --project=scripts scripts/bqw/run_all.jl      # the comparison -> results/bqw/
julia --project=scripts scripts/bqw/origin_start.jl # every solver started AT (0,0,0)
julia --project=scripts scripts/bqw/multistart.jl   # random feasible starts: the
                                                    # conclusions do not depend on x0
python3 scripts/bqw/plot_results.py                 # -> results/bqw/fig_multipliers.png
```

## Files
- `problems.jl` — P1/P2 as raw callbacks (BQW), ADNLPModel (ISMFD), JuMP (Ipopt)
- `bqw.jl` — BQW Algorithm 1: QP subproblem (2.1) with H=I via JuMP+Clarabel,
  feasibility-preserving Armijo (2.2)–(2.3). The QP duals ARE the normalized
  FJ multipliers (c₀u₀ + Σcᵢuᵢ = 1, verified to ~1e-9 each iteration).
- `run_all.jl` — driver; Ipopt trajectories use the waternet capped-max_iter
  re-solve pattern. `julia --project=ISMFD_pkg run_all.jl`
- `plot_results.py` — `../.venv/bin/python plot_results.py`
- `ISMFD_pkg/` — scratch package: current `ismfd_ref/src` + `second_order/`
  with Project/Manifest from ~/ISMFD.jl (old local copy lacks the
  lambda0_bar/lambdaI_bar history fields).

## Results (2026-07-09)

| problem | solver | final x | f₀ | tail-max ‖u/u₀‖∞ | τ (FJ obj. mult.) | status |
|---|---|---|---|---|---|---|
| P1 | BQW | (−1.5e-5, 0.125, 0) | 0.125 | 803 (growing) | 6.2e-4 → 0 | max_iter(2000) |
| P1 | ISMFD | (−1.6e-5, 0.126, 0) | 0.126 | 800 (growing) | 6.2e-4 → 0 | MAX_ITER(2000) |
| P1 | Ipopt w/o perturb | (−5e-11, 0.0079, 0) | 0.0079 | **5.1e7** | — | **fake LOCALLY_SOLVED** |
| P1 | Ipopt w/ perturb | (1e-8, −0.0289, 0) | **−0.0289 < 0** | 2.9e5 | — | LOCALLY_SOLVED, **infeasible** (f₂ = +1e-8) |
| P2 | all four | (−1, 1, 0) | 2 | 11/3 | 3/19 (BQW/ISMFD) | clean convergence |

Key observations:
1. On P1, BQW and ISMFD are nearly **identical** iterate-for-iterate: both
   crawl along x₂ → 0 with bounded simplex-normalized FJ multipliers while the
   KKT-style ratio ‖u/u₀‖ grows like 1/(5x₂⁴) — exactly the FJ manifold
   (predicted 827 at x₂=0.125, observed 803).
2. Ipopt w/o perturb on P1 declares LOCALLY_SOLVED with duals at 5.1e7 —
   the same fake-convergence failure as waternet. With the default 1e-8
   bound relaxation it instead "solves" an infeasible point whose objective
   (−0.029) is below the true optimum (0).
3. On P2 the KKT point at (−1,1,0) has multipliers (5/3, 11/3), τ = 3/19;
   every solver reproduces these to 6 digits. The paper's "unique solution"
   (0,0,0) is unreachable: it lies in a different connected component of X.

## Certification test (`origin_start.jl`, 2026-07-10)

Start every solver AT P2's true solution (0,0,0) (isolated feasible point,
FJ-not-KKT; hand-derived FJ multiplier (τ,u₁,u₂) = (0, ½, ½)):

| solver | stays? | certificate | notes |
|---|---|---|---|
| BQW | yes (drift ~1e-6/10 it) | u = (0.0001, 0.5000, 0.5000), v ≈ 8e-10 | exact FJ certificate from iteration 1 |
| ISMFD (:fj) | yes (drift ~5e-5/200 it) | λ = (0.0001, 0.5000, 0.5000), r_fj = 1.6e-6 | same certificate; kkt_residual stuck at 3e-2 (correct: no KKT cert exists) |
| Ipopt w/o perturb | walks off | duals 1.7e7, LOCALLY_SOLVED | f₀ = −2.9e-8 < 0, infeasible by ~3e-12 |
| Ipopt w/ perturb | walks off | duals 3.5e3, LOCALLY_SOLVED | relaxed-problem KKT point (both fᵢ = 1e-8 active; u₂ = 1/(2·|x₂|) ✓), f₀ = −1.4e-4 |

Note also the start-dependence: Ipopt w/o perturb certifies f₀ = 2 from the
branch start and f₀ = −2.9e-8 from the origin start — two different
"LOCALLY_SOLVED solutions" for the same problem. The FJ-method drift off the
isolated point is QP-solver tolerance leakage (Clarabel ~1e-8): in exact
arithmetic (0,0,0) is the only feasible point of its component.
