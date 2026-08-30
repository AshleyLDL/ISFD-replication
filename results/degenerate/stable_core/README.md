# Stable-core suite: 60 problems, certified before any solver run

The main degenerate suite (the "sixty degenerate test problems" of the
paper's appendix remark): 48 Tier-II positives across 8 structural
templates (P1–P8) plus 12 matched controls (4 Tier I, 4 traps, 4 Tier III).
See `../README.md` for the 2×2 taxonomy these problems populate and
`../theorem_check/` for the per-instance verification of the theorem's
assumption.

## The prediction analogue: certification before running

Like the breadth test's preregistered predictions (`../breadth/README.md`),
this suite separates *what we claim about each problem* from *what the
solver does* — but here the claims are mathematical certificates, produced
by the C1–C7 certifier (`scripts/degenerate/stable_core_certifier.jl`)
**before ISMFD was ever run**, then frozen (SHA-256 stamps in `FROZEN`).
Per instance, 60/60:

* a known analytic minimizer x\* and verified objective reduction (C1, C2);
* an **explicit bounded KKT branch** — stationarity, signs and
  complementarity verified to ≤ 1e−9 — anchored entirely on the healthy
  core, never on a degenerate row (C3, C6); the frozen certification
  tables record λ̄₀(branch) under the 2-norm normalization in force at
  freeze time (the paper's eq. (6) uses the 1-norm; the KKT-scaled
  multipliers are unaffected);
* **MFCQ failure** at x\* for every Tier-II/III instance, by the full
  definition (equality-block rank AND the direction LP, C4);
* an **explicit unbounded ray** of the multiplier set (C5);
* tier classification derived from the certifier, not from the label (C7).

So each Tier-II problem provably has an *unbounded* multiplier set that
nevertheless *contains* a bounded, well-conditioned branch; the question
the campaign answers is whether ISMFD's certificate finds it.

## Conclusions of the 60-problem campaign (`full60/`, 200k-iteration budget)

* **51 of 60**: ISMFD returned a healthy certificate — terminal
  λ̄₀ ≥ 0.05, i.e. KKT-scaled multipliers of norm ≲ 20 — on every Tier-I
  control and on 47 of the 48 Tier-II positives, despite the certified
  unboundedness of their multiplier sets. (45 runs certified KKT_success;
  15 reached the cap, most with a healthy bounded certificate at the cap.)
* **The 9 exceptions are exactly the designed failure classes, and only
  them**:
  * the 4 **traps** (empty healthy core): λ̄₀ ≈ 2·10⁻⁶ — and the collapse
    is genuine, persisting under the max-λ̄₀ reselection rule;
  * the 4 **Tier-III controls** (no KKT multiplier exists): λ̄₀ ≈ 10⁻³ —
    collapse is the *correct* report, since the multiplier set is empty;
  * **P6_3**: the returned certificate parks on a degenerate dual axis
    (λ̄₀ ≈ 3·10⁻⁴), but the max-λ̄₀ selection over the same dual face
    gives λ̄₀ = 2/3 — the returned-vs-selected distinction of the
    appendix theorem in one instance.
* **Zero anomalies in either direction**: no instance collapsed outside
  the designed failure classes, and no trap or Tier-III instance was
  reported as carrying a healthy certificate.

## Ipopt fairness companion (`full60/ipopt_runs.csv`)

Ipopt (default and `bound_relax_factor = 0`) on the same 60 frozen
instances, same frozen starts, tolerance 1e-6
(`scripts/degenerate/stable_core_ipopt.jl`; the 300-iteration cap was
never active — every run self-terminated). Bounded means returned dual
norm ≤ 10² — a *looser* bar than the ≲ 20 the ISMFD column clears:

| | Tier-I controls (4) | Tier-II positives (48) | traps (4) | Tier III (4) | total ≤ 10² |
|---|---|---|---|---|---|
| ISMFD (returned duals) | 4 | 47 | 0 | 0 | **51/60** |
| Ipopt default | 4 | 23 | 0 | 0 | **27/60** |
| Ipopt brf0 | 4 | 15 | 0 | 0 | **19/60** |

Two observations beyond the counts:

* On the 48 Tier-II positives — where a bounded KKT branch *provably
  exists* (certificate C3) — Ipopt returns duals from ~3·10² up to 10⁵⁰ on half of
  them while reporting its `first_order` success status: its scaled
  convergence test divides by the multiplier magnitude, so blow-up and
  "success" coexist.
* On the traps and Tier III (8/8, both arms) Ipopt reports first-order
  success with duals 8.5·10²–5.6·10⁸. On Tier III **no KKT multiplier
  exists** — these are certificates of a point that has none. ISMFD's
  λ̄₀ collapse on the same instances correctly reflects the same
  geometry.

## Files

* `full60/` — the 60-run campaign (runs.csv, per-run trajectories, offline
  dual diagnostics).
* `STABLE_CORE_REPORT.md` — the full report, including the
  construction-invalid record (v1 certifier defect and the 5 repaired
  instances, preserved in `invalid_table_prefreeze_v1.md`).
* `certification_table.md`, `invalid_table.md` (empty at freeze),
  `manifest.md`/`manifest.jl`, `FROZEN` — the pre-run certification
  artifacts.
* `PLAN.md`, `smoke_runs.csv`, `ADDENDUM_longbudget.md` — the staged
  protocol (plan → 12-run smoke → frozen full campaign).
