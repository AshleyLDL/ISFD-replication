# Degenerate-multiplier experiment — report of the 37-instance campaign (v2)

*Development-history document. This reports the earlier 37-instance
campaign (pilot / breadth / sweep / conclusion-test layers), superseded
by the 60-instance stable-core suite — see `README.md` in this directory.
Its conclusion (A) is refined there: two opposing-pair templates stall
primally with M locked (`stable_core/ADDENDUM_longbudget.md`), so the
literal "eventually certifies whenever a bounded certificate exists"
reading does not survive the larger suite.*

*ISMFD vs. Ipopt on problems with degenerate KKT multiplier sets.
37 instances, ~285 ISMFD solves, ~640 solver runs. Code in
`scripts/degenerate/`, data under `results/degenerate/`. The ISMFD
algorithm and its published parameters were never modified.*

**Revision note (v2).** A review of v1 found that its pointwise condition
(H) — "−∇f(x\*) ∈ cone(healthy gradients) + N_X(x\*)" — is equivalent to
Λ(x\*) ≠ ∅ (vanishing rows contribute nothing at x\*), hence holds
automatically whenever ∇f(x\*) = 0 and cannot separate product q ≥ 2 from
the certifiable class, contradicting v1's own usage. Re-deriving the
argument also showed v1's absolute impossibility claim was too strong.
Both are corrected below; the correction produced a sharper, machine-
checkable criterion that additionally retrodicts every slow run.

---

## 1. Setting and exact definitions

NLP: min f(x) s.t. c_I(x) ≤ 0, c_E(x) = 0, x ∈ X = [l, u], data C¹.
Λ(x\*) = KKT multiplier set. ISMFD reports χ-normalized Fritz–John
multipliers λ̄ = (λ̄₀, λ̄_I, λ̄_E) (compact by construction).

**Gauvin's theorem** (Math. Programming 12 (1977) 136–138): at a local
minimum, Λ(x\*) nonempty and bounded ⟺ MFCQ. Mechanism: Λ(x\*) = Λ₀ +
cone{abnormal multipliers}; MFCQ failure ⟺ a nonzero abnormal multiplier
exists (certified per instance by our recession LP).

**Tiers.** I: MFCQ holds (Λ nonempty bounded). II: MFCQ fails, KKT holds
(Λ nonempty, unbounded). III: Λ = ∅ (Fritz–John only).
Note: the pointwise cone condition on ∇f(x\*) is *exactly* Tier-II/III
membership and carries no further information.

**Healthy / dying rows.** An active row is *healthy* if ∇c_i(x\*) ≠ 0
(active bounds ±e_j are always healthy), *dying* if ∇c_i(x\*) = 0.

**Objective-orphaned direction** (machine-checkable,
`scripts/degenerate/orphan_criterion.jl`): a unit d with (i) J_healthy(x\*) d = 0,
(ii) **no feasibility change detected along the tested segment** x\* + t d
(full nonlinear c at sampled t; "locally invariant along d" is asserted
only for families where this is verified analytically — a finite grid
cannot certify all orders), (iii) f non-constant along it. Intuition: a
direction only the objective cares about.

**Trap hypothesis (T)** — *a diagnostic, not a theorem*. An orphaned
direction exists AND there are no healthy rows at all. Mechanism: nothing
anchors λ̄₀ — dying gradients let the subproblem duals drift to the
constraint side, λ̄₀ → 0 switches the objective off, the orphaned
direction freezes, and the loop locks (*permanent* collapse). Observed
regularity, not an implication: in every tested instance with at least one
healthy anchor the loop was at worst transient; we do **not** claim
"healthy row ⟹ λ̄₀ ≥ c eventually". A proof will likely need a
directional *rate* condition rather than the bare healthy-row count —
e.g. boundedness, along the relevant trajectory and over blind directions
d, of the ratio |∇f(x)ᵀd| / (‖J_healthy(x)d‖ + ‖J_dying(x)d‖): if it stays
bounded, bounded multipliers remain possible; if it diverges, projecting
stationarity onto d forces some multiplier to grow.

## 2. Conclusion (corrected)

Framing: *failure of MFCQ makes the KKT multiplier set unbounded, but does
not by itself force the certificates selected by ISMFD to diverge. Across
the tested Tier-II problems, ISMFD consistently recovered bounded KKT
certificates unless its primal trajectory entered a specific degeneracy
trap — an objective-relevant direction invisible to the constraints,
combined with the absence of any nonvanishing constraint-gradient anchor.*

> **(A) Certification.** On every Tier-II instance **without (T)** — 28 of
> 30 — ISMFD terminated with a bounded KKT multiplier: ‖y‖∞ ∈ [0.055, 55],
> λ̄₀ bounded away from 0; 155/155 randomized starts; certificates improve
> as tol → 0. Two distinct slow mechanisms, both instrumented: every
> *stationarity-side* stall or transient lies in the orphan-with-anchor
> cell (E5: 27,335 it with full λ̄₀ recovery; e5_doubled and hybrid_r4
> crawls; the E8 control's crawl; eq_disguise caught mid-transient at
> loose tol), while the remaining slow runs (parab_line, quartic — in the
> no-orphan cell) are *feasibility-side* PL-decay crawls, measured by the
> ρ-instrument. Empirical; zero exceptions.
>
> **(B1) Forced collapse — Tier III (4 instances).** Λ(x\*) = ∅ ⟹ every
> certifying sequence has λ̄₀ → 0 (Corollary 1; a theorem, not solver
> behavior). Observed: λ̄₀ ≤ 0.003 in every run, including c37 where the
> gradients are nonvanishing and Ipopt fake-certifies with a deceptively
> moderate ‖y‖ = 512 ≈ tol^{-1/2}.
>
> **(B2) Trap collapse — Tier II with (T) (product q ≥ 2).** Collapse is
> *mechanistic and trajectory-relative, not absolute*: points with bounded
> certificates exist at every feasibility level (on the s = 0 slice,
> y = (−1, 0) has zero residual), so an oracle that eliminated the orphaned
> variable first could certify. But along the trajectories both solvers
> actually generate, the trap freezes s ≈ 0.464, and at ISMFD's own
> terminal iterates the **min-norm** certificate equals its reported one
> (5.1×10⁵ vs 5.1×10⁵ at tol 10⁻⁶; 1.1×10⁷ both at 10⁻⁸): the report is
> pointwise-optimal — the failure is in the primal path, not the dual
> report. λ̄₀ → 0 here is an honest mechanistic signal, *not* forced by
> Corollary 1.
>
> **(C) Proven.** A stopping point with FJ residual ≤ δ and λ̄₀ ≥ ε carries
> a genuine (δ/ε)-approximate KKT certificate with ‖y‖∞ ≤ 1/ε
> (`scripts/degenerate/theory_note.md`, Proposition 1 / Corollary 2). Precisely: λ̄₀ is not a
> standalone quality score — it measures whether a small FJ residual
> converts *stably* into a KKT residual, and the delivered accuracy is the
> joint quantity δ/λ̄₀. The experiments show this witness is attained
> throughout (A) and honest throughout (B).

Status: (C) and Corollary 1 are theorems; the q ≥ 2 trajectory-relative
divergence is verified computationally (min-norm check,
`q2_recheck.jl`); (A) and the trap trichotomy are empirical laws
(37/37, zero exceptions). Open problem, now sharply posed: first
strengthen (T) from the healthy-row *count* into a directional/rate
condition (the ratio |∇f(x)ᵀd| / (‖J_healthy(x)d‖ + ‖J_dying(x)d‖) along
trajectories is the natural candidate), then *prove that under it the
subproblem dual sequence admits a certifying subsequence with
λ̄₀ ≥ c > 0.* Ruled out as explanations: PL error bounds (tangency/water
violate PL yet certify), CRCQ (E5 satisfies it yet shows the longest
transient).

## 3. The 37-instance census against the criterion

| cell | instances | observed |
|---|---|---|
| Tier II, no orphaned direction (19) | opposing d∈{2,4,10,20}+rotations (6); tangency: equal/unequal radii, ellipse, R³ spheres, parabola, quartic, internal full-dim (7); water ×4; E7; curved-E5 | all certified; parab_line and quartic slow via *feasibility-side* PL crawl |
| Tier II, orphaned + healthy anchors (9) | product q=1; redundant m=3 / m=6geo / nonlinear / 10⁶-scale (e3) / disguised; E5, e5_doubled, hybrid_r4 | all certified; **every stationarity-side transient lies here** |
| Tier II, orphaned + no healthy rows = (T) (2) | product q=2, q=3 | permanent λ̄₀ collapse (2/2) |
| Tier III (4) | e6, b_cubic, b_sqmanifold, c37 | collapse, forced by Corollary 1 |
| Tier I controls (3) | ctrl_samedir (no orphan); E8 and axes_cross (orphan + healthy — E8's stationarity crawl is retrodicted by its cell) | certified, exact multipliers |

Totals: Tier II 19 + 9 + 2 = 30; grouping the controls by geometry the
37-instance partition is 20 no-orphan + 11 orphan-with-anchor + 2 trap +
4 Tier III. Known limitation: the orphan search
probes straight lines, so curved orphans (b_sqmanifold's manifold) escape
it — harmless here since that instance is Tier III. Full table:
`results/degenerate/orphan_criterion.md`.

## 4. Ipopt reference behavior

Erratic where ISMFD is uniform: 0.25 → 2.5×10⁹ across similar instances.
Tolerance ladder: converges (≈√μ) on pure-inequality opposition; diverges
on nonlinear-emergent structures (eq_disguise 3.1×10⁹, water 2.3×10¹⁹)
and under (T); on Tier III it declares first-order success — c37's fake
certificate (‖y‖ = 512) shows multiplier magnitude alone cannot detect
degeneracy; a λ̄₀-type disclosure can.

## 5. Caveats

(A) is empirical and budget-conditional (transients up to ~3×10⁴
iterations; loose tolerances can stop inside a transient — observed once).
The orphan criterion is a working formalization: straight-line probes,
activity/gradient tolerances as in `scripts/degenerate/orphan_criterion.jl`; its "compatible
vanishing rates" refinement for curved geometry is future work. Instances
are small (n ≤ 20), synthetic except the water family; the randomized
parameter sweep beyond 37 instances has not been run.

## 6. Artifacts

`scripts/degenerate/`: families/extra_families/extra20_families.jl,
metrics.jl, harness.jl, validation.jl, pilot.jl, conclusion_test.jl,
breadth_test.jl, grand_sweep.jl, c37_test.jl, q2_recheck.jl,
orphan_criterion.jl, scripts/degenerate/theory_note.md, plots.py.
`results/degenerate/`: pilot/, conclusion_test/, breadth/, sweep/,
orphan_criterion.md, this report.
