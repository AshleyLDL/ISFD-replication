# Stable-core suite — implementation plan (written before code)

*Archival preregistration document, kept verbatim for provenance;
"the task" refers to the internal experiment brief.*

Conventions confirmed from the repository (not assumed):
- inequality rows c(x) <= 0 (lcon=-Inf, ucon=0); equalities lcon=ucon=0;
- Lagrangian L = f + y'c, y_ineq >= 0 (runtime-calibrated sign +1);
- box normals: stationarity grad f + J'y - z_L + z_U = 0, z >= 0 on active
  bounds; the projected residual ||x - clamp(x - (grad f + J'y))|| absorbs
  them exactly;
- ISMFD normalization (from reselect_max_lambda0 doc): subproblem duals on
  the simplex lambda0 + sum(lambdaI) = 1, lambdaE free; chi = 1 + ||lambdaE||_2;
  lambda0_bar = lambda0 / chi. Hence for a KKT branch y the normalized
  objective weight is lambda0_bar = 1 / (1 + sum(y_I) + ||y_E||_2)  [derived,
  documented in certifier C6];
- activity tol 1e-6, rank tol 1e-8 (metrics.jl); MFCQ/recession LPs in
  validation.jl are reused verbatim;
- run/trajectory schemas: RUNS_HDR / TRAJ_HDR from harness.jl, reused.

Construction: x = (u, v, w); core equalities h_j = u_j * s_j * (1 + phi_j(x)^2)
with phi_j(0) = 0 (so grad h_j(0) = s_j e_j, exact); v >= 0 lower-active;
w free; f = a'h_core + b'v + 0.5 w'H w + rho/2 ||h_core||^2. Bounded branch:
y_core = -a, z_v = b > 0, all degenerate-row multipliers 0. Templates P1-P8
append degenerate blocks per the task spec; every instance stores its branch,
its abnormal ray, core row indices, active bound faces, expected tier and
mechanism BEFORE any solver call.

Files: stable_core_families.jl (48 positives: 6 per template x 8; 12 controls:
4 Tier I / 4 Tier II trap-negative / 4 Tier III), stable_core_manifest.jl
(deterministic generation, .jl + .md manifests, SHA-256 freeze stamp),
stable_core_certifier.jl (C1-C7), stable_core_dual_diagnostics.jl (offline
LPs/QPs over the linearized dual band at stored iterates: max lambda0,
min-norm KKT certificate, Q ratio; never fed back), stable_core_smoke.jl
(stratified 13-instance smoke, 1 deterministic start, tol 1e-6, existing
ISMFD config via harness build_ismfd — untouched), stable_core_tests.jl
(focused tests incl. no-modification hash check). Outputs under
results/degenerate/stable_core/ only. Phase A completes and freezes before
any ISMFD call; full sweep NOT launched (command printed only).
Git: single commit of only the new files if everything reconciles.
