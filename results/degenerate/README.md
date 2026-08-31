# Degenerate test problems — start here

61 problems (60 stable-core instances + the paper's drinking-water network)
probing when ISMFD's multiplier estimate remains bounded under constraint
degeneracy. The paper presents only the drinking-water network. This
directory holds the full suite behind the appendix theorem on the
maximum-λ̄₀ selection.

## The map: two conditions, four outcomes

The theorem's assumption has two working parts, and every instance lands in
one cell of the resulting 2×2 table:

* **strict limiting multiplier** — at the limit point there is an FJ
  multiplier vector with λ₀ > 0, strictly positive on the active branches/faces.
* **uniform surjectivity** — the core matrix (objective gradient,
  active constraint gradients, active box normals, plus the normalization
  row) spans ℝⁿ⁺¹ with a uniform smallest singular value along the
  trajectory tail.

Cell assignments use the definitive full60 campaign (200,000-iteration
budget) for outcomes and the theorem check for hypotheses.

| | surjectivity holds | surjectivity fails |
|---|---|---|
| **multiplier exists** | **guaranteed bounded** (the theorem): drinking-water network, P6_3, P8_1–3, ctrl_I_2/4 — selected λ̄₀ ∈ [0.14, 0.67] | **no guarantee, both outcomes occur**: bounded (P1, P2, P5, P6_5, P7_1/4, P8_4–6, ctrl_I_1/3, and — after long transients — P4_1–4, P7_2/5 with λ̄₀ = 0.21–0.46) *and* collapsed (traps — the multiplier condition holds only vacuously) |
| **no such multiplier** | collapse (ctrl_III_3) | **collapse**: Tier III (the KKT multiplier set is *empty*) |

For P4_1–4 and P7_2/5 the 20k-budget theorem check ran mid-transient
(the active support had not settled), so its hypothesis verdicts are not
informative for them. At the campaign budget all six end with λ̄₀ bounded away from zero
(`stable_core/ADDENDUM_longbudget.md`).

The three lessons the table encodes:

1. Only the top-left cell is uniformly safe — that is the theorem.
2. The top-right cell contains both outcomes, which is why neither
   condition alone suffices. The trap families sit there with perfectly
   independent (single-column) cores: **column independence cannot replace
   surjectivity** — the selected λ̄₀ collapses to ≤ 6·10⁻⁶ even under the
   max-λ̄₀ reselection rule.
3. In the bottom row, collapse of λ̄₀ is the *correct* report: at Tier III
   points no KKT multiplier exists at all (the set is empty, not
   unbounded).

**Summary.** In the tested degenerate families, every observed collapse of
the selected λ̄₀ coincided with failure of either the uniform-surjectivity
condition or the strict limiting-multiplier condition. No collapse was
observed in the instances whose computed tails satisfied all corresponding
diagnostics. At the same time, several instances outside the scope of the
theorem still had selected λ̄₀ bounded away from zero, illustrating that
the conditions are not necessary.

## Four problems to look at first (one per outcome)

**P6_3** (guaranteed cell, also the clearest returned-vs-selected example):
min ½h₁ + (1, 0.5, 0.25, 2)ᵀv s.t. h₁ = 0, h₁² = 0, v ≥ 0, with
h₁(x) = u₁(1+φ(x)²), φ a smooth function of the remaining variables
(see `scripts/degenerate/stable_core_families.jl`). The solver's returned multipliers have λ̄₀ ≈ 3·10⁻⁴.
The max-λ̄₀ selection over the same dual face gives λ̄₀ = 2/3.

**P1_1** (bounded without guarantee): min 1.5h₁ + 2h₂ + v + w² s.t.
h₁ = h₂ = 0, (h₁ + ½h₂)² = 0, v ≥ 0. The squared row is redundant with a
vanishing gradient — its multiplier is free, and the KKT multiplier set
Λ(x*) is unbounded — yet
λ̄₀ = 0.22 in the campaign.

**ctrl_trap_1** (collapse despite bounded multipliers existing):
min 2u₁² + ½u₂² s.t. u₁² = 0, u₂u₁² = 0 on [−2,2]². Every gradient
(including ∇f) vanishes at x* = 0, so Λ(x*) = ℝ² — but nothing anchors
the objective weight along the trajectory and the selected λ̄₀ collapses.

**ctrl_III_2** (no KKT multiplier exists): min −0.6(x₁−½x₂) + ½‖x‖²
s.t. (x₁−½x₂)³ = 0. At x* = 0 the constraint gradient vanishes while
∇f(0) ≠ 0: only the abnormal Fritz–John multiplier exists, and λ̄₀
correctly collapses (5·10⁻⁴).

## ISMFD vs Ipopt on the same 60 problems

Same frozen instances and starts, tolerance 1e-6
(`stable_core/full60/ipopt_runs.csv`, runner
`scripts/degenerate/stable_core_ipopt.jl`). Ipopt's 300-iteration cap was
never active (every run self-terminated). The ISMFD column is the full60
campaign under its 200k cap. "Bounded" means returned dual norm ≤ 10² — a
looser bar than the ≲ 20 the ISMFD column clears:

| bounded duals | Tier-I (4) | Tier-II positives (48) | traps (4) | Tier III (4) | total |
|---|---|---|---|---|---|
| ISMFD (returned, no selection) | 4 | 47 | 0 | 0 | **51/60** |
| Ipopt default | 4 | 23 | 0 | 0 | **27/60** |
| Ipopt `bound_relax_factor=0` | 4 | 15 | 0 | 0 | **19/60** |

On half of the Tier-II positives — where a bounded KKT branch provably
exists — Ipopt returns duals from ~3·10² up to 10⁵⁰ while reporting
first-order success (its convergence test scales by the multiplier
magnitude). On the traps and the KKT-empty Tier III it reports success
with duals up to 5.6·10⁸. ISMFD's λ̄₀ collapse there correctly reflects
the same geometry. Details in `stable_core/README.md`.

## Budgets

All runs use tolerance 1e-6 and the campaign configuration
(M_lower = 0.1, beta = 1e-3, theta = 500, proximal-gradient reduction, exact
acceptance test (5b), scalar-regularized formulation):

| run | iteration cap | time cap per instance |
|---|---|---|
| stable-core campaign (`stable_core/full60/`) | 200,000 | 900 s |
| breadth test (`breadth/`) | 100,000 | 420 s |
| theorem check (`theorem_check/`) | 20,000 | 90 s |

The theorem check uses the lighter budget deliberately: it verifies the
assumption's hypotheses on the trajectory tail, not final convergence. The
definitive long-budget outcomes are the full60 campaign's. Instances that
terminate at the cap with M_k‖d^k‖ not tending to zero are excluded from
the taxonomy's claims (see the note at the end).

## Where everything lives

* `theorem_check/` — per-instance verification of the assumption
  (support/face stability, σ_min of the core matrix, multiplier
  margin LPs, reselection probes) and the findings. Regenerate with
  `julia --project=scripts scripts/degenerate/theorem_check.jl`.
* `stable_core/` — the 60-instance campaign (runs, trajectories, offline
  dual diagnostics) and the C1–C7 pre-solver checks.
* `pilot/`, `breadth/`, `sweep/`, `conclusion_test/` — earlier layers of
  the experiment (development history, superseded by the stable-core
  suite for the taxonomy above).
* Problem definitions: `scripts/degenerate/stable_core_families.jl`
  (templates P1–P8 and the control classes, each instance runnable in
  isolation).

Fourteen Tier-II instances end at the 200k cap (P3_1–6, P4_5/6,
P6_1/2/4/6, P7_3, P7_6 — ctrl_III_3 also caps but is classified above).
They sit outside the theorem's standing assumption — no convergent
subsequence with M_k‖d^k‖ → 0 to which the theorem applies — and are excluded from the
table's hypothesis claims, although several still show λ̄₀ bounded away from zero at
the cap. The mechanism (an M-locked primal stall on opposing-pair
templates) is characterized in `stable_core/ADDENDUM_longbudget.md`.
