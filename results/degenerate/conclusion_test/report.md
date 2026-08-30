# Conclusion stress test — prediction vs outcome

*Development-history layer (pre-stable-core). The net conclusion at the
end was later refined: on the stable-core suite two instances show a
third outcome (an M-locked primal stall) — see
`../stable_core/ADDENDUM_longbudget.md`.*

Preregistered predictions in `conclusion_test.jl` (PRED); 
bounded means ‖y‖ ≤ 100.0, blow-up means ≥ 10000.0.

| instance | multiplier set (C1) | ISMFD (C2/C3) | IPOPT |
|---|---|---|---|
| e1_rotated_opposing | rec-LP 4.0e+00 → unbounded ✓ | 1.60e+00 (λ̄0=0.163) bounded = pred ✓ | 9.40e+00 bounded ≠ pred ✗ |
| e2_threefold | rec-LP 3.0e+00 → unbounded ✓ | 2.58e-01 (λ̄0=0.714) bounded = pred ✓ | 7.85e+00 bounded ≠ pred ✗ |
| e3_extreme_scale | rec-LP 1.0e+00 → unbounded ✓ | 4.93e-01 (λ̄0=0.670) bounded = pred ✓ | 1.00e-04 bounded = pred ✓ |
| e4_tangent_spheres | rec-LP 2.0e+00 → unbounded ✓ | 1.05e+00 (λ̄0=0.322) bounded = pred ✓ | 9.09e+00 bounded ≠ pred ✗ |
| e5_eq_redundant_ineq | rec-LP 1.0e+00 → unbounded ✓ | 1.95e+05 (λ̄0=0.000) BLOWS ≠ pred ✗ | 9.09e+00 bounded ≠ pred ✗ |
| e6_kkt_empty | rec-LP 1.0e+00 → unbounded ✓ | 5.01e+02 (λ̄0=0.002) BLOWS = pred ✓ | 1.79e+08 BLOWS = pred ✓ |
| e7_partial_vanishing | rec-LP 1.0e+00 → unbounded ✓ | 1.00e+00 (λ̄0=0.500) bounded = pred ✓ | 1.00e+00 bounded ≠ pred ✗ |
| e8_control_bounded | rec-LP 1.5e-15 → bounded ✓ | 5.00e-01 (λ̄0=0.500) bounded = pred ✓ | 5.00e-01 bounded = pred ✓ |

## Post-hoc amendment: E5 is transient, not a counterexample

Rerun with `max_iter = 200000`: **KKT_success at 27,335 iterations**,
x = (0, 1) exact, kkt = 2.7e-7, and λ̄0 recovers from 2.6e-6 back to 0.5.
The cross-type cancellation (equality gradient = −inequality gradient)
causes a ~25k-iteration transient in which the subproblem duals ride the
FJ recession ray; the algorithm then exits the episode on its own.
Cost: iterations (Ipopt needs 9), not correctness.

**Net conclusion over all 13 instances**: whenever a bounded trajectory
KKT certificate exists, ISMFD eventually finds one; where none can exist
(product q≥2, e6_kkt_empty), it reports the Fritz–John collapse honestly
(λ̄0 → 0) while Ipopt declares first-order success with multipliers of
size 1e8–1e19.
