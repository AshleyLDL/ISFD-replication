# Stable-core degeneracy suite — report

60 instances (48 positive Tier-II across 8 structural templates, 12 matched
controls), generated deterministically, certified mathematically before any
solver run, frozen (SHA-256 stamps in `FROZEN`), then smoke-tested through
the **unchanged** ISMFD implementation (registered CUTEst configuration,
first-order arm, tol 1e-6, existing 5000-iteration budget, one frozen
deterministic start per instance).

## Proven by construction or certification (per instance, 60/60)

* known analytic local minimizer x\* with the objective reduction
  f − f\* = bᵀv + ½wᵀHw (or the family-specific equivalent) verified on
  feasible samples (C1, C2);
* an explicit bounded KKT branch (y_core = −a on the stable core, z = b on
  active bounds, zero on every degenerate row), verified for stationarity,
  signs and complementarity to ≤ 1e−9 (C3), with normalized objective
  weight λ̄₀(branch) = 1/(1 + Σy_I + ‖y_E‖₂) recorded per instance;
* MFCQ failure at x\* for every Tier-II/III instance, using the FULL
  definition — equality-block rank AND the direction LP (C4). The v1
  certifier tested only the direction condition; this was corrected and
  documented (see `FROZEN`, revision note);
* an explicit abnormal/recession ray, verified stationary and sign-feasible
  at t ∈ {0, 1, 10³} (C5), hence an unbounded full multiplier set;
* stable-core conditioning: the certifying map
  M = [J_coreᵀ | −e_j (active bounds)] has full column rank with
  σ_min ≥ 10⁻⁶ (mixed-scale P7 instances: σ_min tracks the row scale, all
  above threshold), and the core columns alone certify −∇f — the bounded
  branch never leans on a degenerate row (C6);
* tier classification from the certifier, not the label (C7): 30 Tier II
  positives + 2 Tier-II trap controls certified Tier II... precisely:
  48 positives + 4 trap controls certified Tier II, 4 Tier I, 4 Tier III.

**Construction-invalid record.** The v1 certification pass flagged 38
instances: 33 were a certifier defect (C4 missing the equality-rank half of
MFCQ — the mathematical formulation was corrected, per the task's explicit
instruction, and documented); 5 were genuine construction defects
(P8_{1,2,4,5}, ctrl_I_4: the active bound set coincided with the support of
the dropped redundant node row, making the certifying core column-
deficient). The defective versions are preserved in
`invalid_table_prefreeze_v1.md`; the repair (active sets moved off that
support) is documented in the family file and in `FROZEN`. Final
certification: 60/60, `invalid_table.md` empty. No solver result was
observed before the (re-)freeze.

## Observed numerically (smoke, 12 stratified runs)

| id | status | it | feas | indep. stat | λ̄₀ | ‖y‖∞ |
|---|---|---|---|---|---|---|
| P1_1 | KKT_success | 14 | 1e−10 | 8e−07 | 0.224 | 2.39 |
| P2_1 | KKT_success | 14 | 7e−07 | 4e−07 | 0.551 | 0.67 |
| P3_1 | MAX_ITER | 5000 | 7e−05 | 4e−01 | 0.227 | 1.00 |
| P4_1 | MAX_ITER | 5000 | 3e−10 | 4e−01 | 0.0004 | 7.5e+05 |
| P5_1 | KKT_success | 21 | 1e−07 | 6e−10 | 0.484 | 0.76 |
| P6_1 | MAX_ITER | 5000 | 8e−18 | 4e−01 | 0.286 | 1.00 |
| P7_4 (n=20) | KKT_success | 27 | 9e−07 | 6e−12 | 0.376 | 1.06 |
| P7_6 (scales 1e−3/1/1e3) | MAX_ITER | 5000 | 6.8e−01 | 3e−11 | 0.470 | 0.65 |
| P8_1 | KKT_success | 18 | 9e−07 | 3e−08 | 0.309 | 1.50 |
| ctrl_I_1 | KKT_success | 14 | 1e−11 | 4e−07 | 0.414 | 1.00 |
| ctrl_trap_1 | KKT_success* | 223 | 1e−06 | 3e−08 | 0.000002 | 5.1e+05 |
| ctrl_III_1 | KKT_success* | 198 | 1e−06 | 2e−11 | 0.002 | 4.0e+02 |

\* status codes can report success with enormous de-normalized multipliers;
the disclosure is λ̄₀, exactly as in the earlier experiments.

Reading: 5/9 positive smoke instances (P1, P2, P5, P7_4, P8) converged
quickly with bounded multipliers close to the certified branch — including
the n = 20 embedding. P3_1/P6_1 (opposing-pair blocks) stalled in a
stationarity crawl at ≈ 0.4 with healthy λ̄₀ and bounded ‖y‖ = 1.0 within
the 5000-iteration budget. P4_1 (cross-type block) was caught mid
FJ-ray transient (the known E5 mechanism; E5 needed 27k iterations). P7_6
shows the certified-but-badly-scaled instance defeating the restoration
within budget (feasibility stalled at 0.68) — retained, not discarded.
Controls behaved exactly as certified (trap → λ̄₀ collapse with min-norm-
sized 5.1e5 multiplier; Tier III → λ̄₀ = 0.002).

**Dual diagnostics** (offline, never fed back; `dual_diagnostics.md`):
the three intended situations are all observed and distinguished, e.g.
P4_1: at iteration 1 a bounded branch exists (m_min = 1.98,
λ̄₀_max = 0.335) while the reported dual rides the ray
(m_rep = 1.2e5, Q = 5.9e4 → "other-branch"); from iteration ~1251 the
primal point itself admits no bounded certificate within the band
("no-bounded-branch"). Converged runs report Q ≈ O(1)
("tracks-min-branch").

## Not proved (and not claimed)

* that every ISMFD dual solution is bounded;
* that one healthy row suffices for bounded tracking;
* that all Tier-II non-trap problems satisfy the stable-core condition;
* that existence of a bounded branch forces the solver to select it
  (P4_1's early iterations are a live counterexample);
* that failure of the stable-core certifier implies multiplier divergence.

## Reproduction

Phase A (generation + certification + freeze):
```
julia --project=scripts scripts/degenerate/stable_core_manifest.jl
julia --project=scripts scripts/degenerate/stable_core_certifier.jl
```
Phase B (smoke):
```
julia --project=scripts scripts/degenerate/stable_core_smoke.jl
```
Tests:
```
julia --project=scripts scripts/degenerate/stable_core_tests.jl
```
Full sweep (NOT launched in this task; enable after smoke review — the
entry point currently refuses by design):
```
julia --project=scripts scripts/degenerate/stable_core_smoke.jl full
#   intended grid: all 60 instances x >= 2 starts x tol in {1e-4,1e-6,1e-8},
#   plus dual diagnostics at every checkpoint.
```

## Unresolved issues

1. P3/P6 opposing-block stationarity crawl (stat ≈ 0.4 at budget) — same
   family as the earlier E8/opposing crawls; needs either longer budgets in
   the full sweep or a separate mechanism study.
2. P7_6 (mixed 1e−3/1/1e3 scaling): restoration stalls at feas 0.68; the
   certified core is sound (σ_min above threshold), so this isolates a
   restoration-scaling sensitivity, not a certification gap.
3. The diagnostics band is a componentwise linearization of the prox
   residual; it is exact only in the small-step regime (guarded, and
   flagged "diag-LP-failed" otherwise).
