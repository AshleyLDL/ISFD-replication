# Addendum: 200,000-iteration reruns and the full 60-instance campaign

P4_1: KKT_success at 68,468 iterations; lambda0_bar recovers 5e-7 -> 0.300,
||y|| = 1.54 (bounded branch attained). Third confirmation of the E5
cross-type transient-with-recovery mechanism.

P3_1, P6_1: permanent primal stall, not a crawl. Diagnosis (P6_1): by
iteration ~556, M = 5.63e13, ||d|| = 6.6e-15, x frozen at the feasible
non-stationary point (0, 0.3913, 0.0571), kkt residual constant 0.395 for
200k iterations. Deadlock: the restoration phase pumps M via the
infeasibility-coupled floor / failed descent tests; after feasibility the
trust-region shrink rule requires accepted progress, which machine-zero
steps cannot produce, so M never decreases. The opposing-inequality block
on top of an equality core reproduces the known HS102 / noisy-(3a)
M-explosion family deterministically.

Consequence for the earlier conclusion: the honesty half is intact (no
false certification: status MAX_ITER with visible residual 0.4; the
healthy-looking lambda0_bar = 0.286 belongs to a non-certifying point and
is never presented as a certificate). The literal "eventually finds a
bounded certificate whenever one exists" clause is falsified by these two
instances: the solver-side classification becomes a trichotomy —
attained (fast or via transient) / honest collapse (uncertifiable) /
M-locked primal stall (new cell, mechanism characterized above).

## Full 60-instance run (200k budget, tol 1e-6)

45/60 KKT_success. Converged certifiable runs: 33/34 on the bounded branch
(||y|| in [0.31, 2.5]); 1 exception P6_3 — valid certificate but selected
3.5e3 up the zero-gradient row's free ray; dual diagnostics prove the
certified branch (lambda0_bar = 0.667, m = 0.50) exists at the SAME
stopping point (Q = 7006, "other-branch"), and reporting-only reselection
recovers it exactly (0.0003 -> 0.6667, trajectory unchanged) — reselection was deliberately left
disabled in all campaigns and used only as a reporting-time diagnostic
(see ../theorem_check/README.md).
M-lock is template-level: 13/13 instances containing an opposing
inequality pair over an equality core lock (M 1e12-1e14, steps ~ 1e-14);
zero exceptions either way. Cross-type transients: 6/6 recover at
55k-75k iterations. Networks (P8): 6/6 fast and bounded. Controls 12/12
as certified (incl. trap_4: a bound anchor does NOT rescue an orphaned
direction it cannot cover).
