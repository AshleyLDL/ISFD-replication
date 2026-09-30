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

ISMFD runs with ε_stat = 10⁻⁴ and ε_feas = 10⁻⁵, the tolerances of the
CUTEst benchmark, so the three experiments of the paper share one stopping
criterion. The iteration cap is 5000 (the reported run stops at 3). The
reported row uses the **ProxLin** reduction with
`M_lower = 0.1`, `β = 1e-3`, `θ = 500` (`recorders.jl`, `certify.jl`).
`M_lower` is load-bearing for the reported dual: the primal trajectory is
M-independent here, but the degenerate dual face at d ≈ 0 shifts with the
M·I scaling, and `M_lower = 0.1` is what gives the ≈ 0.585 multiplier norm.
`reduction_comparison.jl` runs the same configuration with PG and GN.

Ipopt runs with `tol = 1e-4` and `constr_viol_tol = 1e-5`, the
counterparts of ISMFD's two tolerances in Ipopt's termination test, with
`max_iter = 5000` (harmonized with ISMFD's cap, and never reached) and
`acceptable_iter = 99999`, so its looser "acceptable" exit is disabled.
The original authors ran Ipopt at `tol = 1e-6` with `max_iter = 300`, and
an earlier version of these files used `tol = 1e-6` for both solvers.
The dual-trajectory recorder additionally re-solves Ipopt with caps
k = 0, ..., 60.

## Starting point

Both solvers start from w⁰ = 10⁻²·**1**₆. ISMFD is given it as the
`ADNLPModel` start (`waternet_nlp`), Ipopt through the `start` values of
`waternet_jump`.

The `start` values are numerically inert and were added only so that the
shared starting point is visible in the code rather than implied. With a
lower bound of 0 on every variable and Ipopt's default
`bound_push = 10⁻²`, an unset start of 0 is lifted to exactly 10⁻², which
is the same point. A run of both conventions on the campaign platform
(PACE, x86_64-linux-gnu, job 13761278, at the tolerances above) gives,
for the two reported rows:

| row | start unset (0, lifted) | start set to 10⁻² |
|---|---|---|
| `bound_relax_factor = 0` | 6 it, ‖y‖∞ = 2.981552e14, r_fp = 2.19e8 | identical in every digit |
| default | 19 it, ‖y‖∞ = 4.958029e11, r_fp = 0.287 | identical in every digit |

At the earlier tolerance of 1e-6 (job 13679282) the default row differed
in the seventh significant figure of ‖y‖∞, from the `bound_relax_factor`
arithmetic, with every printed value unchanged.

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
