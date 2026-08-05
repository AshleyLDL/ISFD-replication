# Drinking-water multiplier experiment

Reproduces the drinking-water network example from Haeser, Hinder & Ye,
*"On the behavior of Lagrange multipliers in convex and nonconvex infeasible
interior point methods"* (arXiv:1707.07327), and adds **ISMFD** as a fourth
solver alongside **OnePhase** (their "well-behaved" IPM) and **IPOPT**
(with / without its native perturbation).

Output: per-iteration `||y_k||_inf` trajectories (Fig. 2 style) + a Table-1-style
summary of max dual over the last 20% of iterations.

## Files
- `waternet.jl`   — the problem, as both an `ADNLPModel` (ISMFD, OnePhase) and a
  JuMP model (IPOPT). **Uses the authors' code constants** (supply 1, demands
  0.5/0.5), not the printed eq. (27) constants — see the header comment.
- `recorders.jl`  — one dual-trajectory recorder per solver.
- `run_all.jl`    — runs all four, writes `results/`.

## Running on PACE
Run inside the existing ISMFD Julia project so `ISMFD`, `Clarabel`, `NLPModels`
are already available, then add the extra deps once:

```julia
julia --project=/path/to/ismfd_env
julia> import Pkg
julia> Pkg.add(["OnePhase", "Ipopt", "ADNLPModels", "JuMP", "DataFrames", "CSV", "Plots"])
```

Then:
```bash
julia --project=/path/to/ismfd_env waternet/run_all.jl
```

(If `ISMFD` is a dev/path package, `Pkg.develop(path="ismfd_ref")` first.)

## Expected result (paper Table 1, drinking water)
| solver | iters | max dual |
|---|---|---|
| OnePhase | 9 | ~1.7  (bounded; strict comp. fails) |
| Ipopt w/o perturb | 6* | ~1.2e4  (*dual calc fails, terminates unsuccessfully) |
| Ipopt w/ perturb | 44* | ~1.9e3 |
| **ISMFD** | ? | **the open question** — bounded iff ISMFD reduces primal feasibility at the mu rate (paper condition (3c)) at this MFCQ-failing point |

## First-run checks (installed-version API drift to verify)
These are the spots most likely to need a one-line tweak against whatever
OnePhase.jl / Ipopt.jl versions are on PACE:
1. `OnePhase.get_col(hist, :y_norm)` — confirm the column symbol; if OnePhase
   doesn't expose `y_norm`, compute it from `get_col(hist, :x)` / `get_col(hist, :y)`
   or from `get_y(iter)` at the end.
2. `one_phase_solve(nlp)` accepting an `ADNLPModel` (README shows a CUTEstModel;
   both are `AbstractNLPModel`, so it should work — if not, wrap via NLPModelsJuMP
   from `waternet_jump()`).
3. `unsafe_backend(m).inner` field names `mult_g`, `mult_x_L`, `mult_x_U` in the
   installed Ipopt.jl.
4. ISMFD `result.x` ordering is `[x1,x2,x3,h1,h2,h3]`, so `result.x[4]` is h1.
