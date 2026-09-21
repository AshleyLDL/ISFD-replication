# Drinking-water network: multiplier behaviour under CQ failure

The degenerate instance of Haeser, Hinder and Ye (Math. Program. 186, 2021 —
`HaeserHinderYe2021` in `docs/references.bib`). MFCQ fails at the optimum, so
the multiplier set is unbounded and an interior-point method that drives primal
feasibility faster than its barrier parameter must let ‖y‖∞ diverge. ISMFD
returns bounded multipliers in three steps.

We reproduce the instance from the authors' **code** (supply 1, demands
0.5/0.5), not the constants printed in their eq. (27) — only the code instance
matches the optimum h₁ = 0.5^1.8 ≈ 0.287 that the paper reports. See the header
of `waternet.jl`.

## Files

| file | role |
|---|---|
| `waternet.jl` | the problem, as an `ADNLPModel` (ISMFD) and a JuMP model (Ipopt) |
| `recorders.jl` | per-iteration dual-trajectory recorder for each solver |
| `run_all.jl` | runs ISMFD and Ipopt (with and without bound relaxation) → `results/waternet/` |
| `certify.jl` | the residual and multiplier cells of the paper's table, checked against the analytic optimum → `results/waternet/certify.log` |
| `lambda0_sweep.jl` | 56 starting points × {reselection off, on}, showing the conclusions do not depend on x⁰ |
| `reduction_comparison.jl` | the same run with each of the three reduction routines → `results/waternet/reduction_comparison.csv` |

## Stopping tolerances and budgets

ISMFD runs with ε_stat = ε_feas = 10⁻⁶ and an iteration cap of 5000
(it stops at 3). The reported row uses the **ProxLin** reduction with
`M_lower = 0.1`, `β = 1e-3`, `θ = 500` (`recorders.jl`, `certify.jl`).
`M_lower` is load-bearing for the reported dual: the primal trajectory is
M-independent here, but the degenerate dual face at d ≈ 0 shifts with the
M·I scaling, and `M_lower = 0.1` is what gives the ≈ 0.585 multiplier norm.
`reduction_comparison.jl` runs the same configuration with PG and GN.

Ipopt runs with `tol = 1e-6`, `max_iter = 5000` (harmonized with ISMFD's
cap, and never reached), and `acceptable_iter = 99999`, so its looser
"acceptable" exit is disabled. The original authors used `max_iter = 300`.
The dual-trajectory recorder additionally re-solves Ipopt with caps
k = 0, ..., 60.

## Initialization (paper: ISMFD at w⁰ = 10⁻²·1₆, Ipopt shifted there by bound_push)

The two solvers reach that starting point differently. ISMFD is passed
`x0 = fill(1e-2, 6)` explicitly (`waternet.jl`, `waternet_nlp()`). Ipopt is
given **no** starting point: JuMP hands it the zero vector, and Ipopt's own
`bound_push` (default 10⁻²) moves the start off the active bounds to
10⁻²·**1** before the first iteration — exactly 10⁻²·**1** in the
`bound_relax_factor=0` run, and ≈ 10⁻² − 10⁻⁸ in the default run because the
bounds are first relaxed by ~10⁻⁸. So the effective starting point is the
same for both methods. By design there is no `set_start_value` call in
`waternet.jl`.

## Running

```
julia --project=scripts scripts/waternet/run_all.jl
julia --project=scripts scripts/waternet/certify.jl
julia --project=scripts scripts/waternet/lambda0_sweep.jl
```

The OnePhase solver of Hinder and Ye, which the original comparison also
included, is not part of this package: it pins an incompatible JuMP/MOI
generation, and the paper's comparison is ISMFD against Ipopt.
