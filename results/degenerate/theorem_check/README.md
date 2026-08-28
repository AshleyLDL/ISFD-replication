# Theorem check: boundedness of the maximum-λ̄₀ selection

Per-instance verification of the hypotheses of the bounded-multiplier-
selection theorem (paper appendix "A bounded multiplier selection") on the
60 stable-core instances plus the water network. Regenerate with

```
julia --project=scripts scripts/degenerate/theorem_check.jl   # ~40 min
```

For each instance, ISMFD runs under the suite's registered configuration;
the checker then evaluates, on the trajectory tail:

* **(i/ii)** fixed positive-dual inequality support 𝒮 with λ₀ > 0, and a
  fixed set ℬ of active box faces (columns `i_S_stable`, `i_l0_pos`,
  `ii_B_stable`);
* **(iii), surjectivity half**: σ_min of the augmented certifying matrix
  𝒜ₖ at tail iterates, with ℰ₀ = the healthy core rows (columns
  `iii_sigma`, `iii_row_ok` for 𝒜ₖ𝒜ₖᵀ ⪰ σ²I_{n+1}, `iii_col_ok` for
  column independence only);
* **(iii), strict-certificate half**: the margin LP at x* — maximize t
  subject to 𝒜*θ = (0,1), λ₀ ≥ t, λ_𝒮 ≥ t, ν_ℬ ≥ t (columns
  `iv_margin`, `iv_ok`);
* `Mk_dnorm` (the standing assumption M_k‖d^k‖ → 0) and the observed
  terminal `lambda0_bar`.

`reselect_probe.txt` holds the rule-(S) reselection runs for the collapse
candidates.

**Returned vs selected duals.** The campaign's `lambda0_bar` values are the
duals returned by the Clarabel subproblem solve (`reselect_multipliers =
false`), *not* the rule-(S) selection. Since the returned dual is itself a
point of the dual face over which (S) maximizes, the returned λ̄₀ is a
lower bound on the selected λ̄₀ — so wherever the returned value is
already healthy, the theorem's conclusion holds a fortiori. Rule (S) was
evaluated explicitly (`reselect_multipliers = true`, reporting-only) on
the collapse candidates: it rescues P6_3 (2/3 vs 3·10⁻⁴, hypotheses hold)
and does not rescue the traps or P4_1/P7_2 (≤ 6·10⁻⁶, hypotheses fail).
For Tier III no probe is needed: the margin LP at x* is infeasible, so no
selection over any dual face can produce a healthy certificate.

## Findings

* **No counterexample.** On every instance satisfying all hypotheses
  (water network, P6_3, P8_1–3, ctrl_I_2, ctrl_I_4) the selected λ̄₀ is
  bounded away from zero (0.14–0.67). The water network satisfies the
  full assumption with σ = 0.54 and margin 0.5.
* **Every observed collapse of the selected λ̄₀ coincides with the
  failure of an identifiable hypothesis.** The strict-certificate
  condition fails when no KKT multiplier exists at x* (Tier III: the
  margin LP is infeasible — the multiplier set is *empty*, not
  unbounded). The uniform-surjectivity condition fails when the
  certifying core degenerates along the trajectory (trap families: the
  healthy core is empty, and the selected λ̄₀ collapses even under
  rule (S) — reselected values ≤ 6·10⁻⁶). No collapse occurred while
  all hypotheses held.
* **The conditions are sufficient, not necessary.** Many instances
  (P1, P2, P5, most of P7/P8) violate the surjectivity condition —
  free directions or duplicated core rows leave the span short of
  ℝ^{n+1} — yet exhibit bounded selected multipliers.
* **Column independence alone is not enough.** The trap families have
  well-conditioned (trivially independent) core columns and satisfy the
  strict-certificate condition vacuously, yet their selected λ̄₀
  collapses; only the full row-surjectivity requirement excludes them.
  This shows the remark accompanying the theorem is sharp.
* **P6_3** separates the returned from the selected certificate: the
  returned dual gives λ̄₀ ≈ 3·10⁻⁴ while the rule-(S) selection gives
  λ̄₀ = 2/3 on the same dual face.
