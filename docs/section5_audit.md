# Section 5 audit — paper text vs implementation (2026-08-14)

Four-way audit of the numerical section (`equality_last_attempt (4).tex`)
against `src/`, the campaign drivers, Boob's released Python, and archived
results. Verdicts carry file:line evidence; the critical ones were
re-verified by hand. Legend: **WRONG** = claim false as written;
**INCOMPLETE** = true but omits something that changes results;
**OK** = verified match.

## A. Claims that are wrong as written

### A1. Second-order acceptance tests (setup, SO paragraph) — WRONG (critical)
Paper: "In (3a) and (3c), the term M‖d‖² is replaced by dᵀQ_k(M)d, while
(3b) is unchanged."
Code: even with `second_order=true`, ALL acceptance tests use the scalar
M‖d‖²: (3a) at `solver.jl:883-885`, (3c) at `solver.jl:909`; `dᵀBd` never
enters any test. The fields `eta_F` / `require_SO_better` (documented as the
dᵀQd test) are declared but never read. Curvature enters ONLY the
subproblem objective Q_k = M·I + B_k.
Fix: "The curvature enters only the subproblem objective, ½dᵀQ_k(M)d in
place of (M/2)‖d‖²; the acceptance tests (3a)–(3c) are unchanged and use
the scalar M_k‖d‖²."
(Confirmed OK: B_k uses RAW previous-iteration multipliers,
`solver.jl:951-956`, `second_order.jl:91-107`; shift formula
max{M, 1e-8 − λ_min(B_k)}; k=0 falls back to first-order.)

### A2. Waternet λ̄₀ sentence — WRONG under current code (critical)
Paper: "λ̄₀ ≈ 0.53, rescaling factor ≈ 1.9."
Under HEAD (1-norm χ, commit f0eea61, matching paper eq. (6)) the rerun
gives **λ̄₀ = 0.365, factor 1/λ̄₀ = 2.74**. All table cells are χ-invariant
(‖y‖∞ = 0.585 etc.) and unchanged; only this sentence moves.

### A3. Waternet table cells — stale numbers (moderate)
Paper: |h1−h1*| = 3.6e-11, R_stat = 7.8e-8. These trace to the July
frozen-snapshot run (3.6e-11) and an unarchived session value (7.8e-8).
Current archived certify + fresh rerun: **3.0e-11 and 4.6e-11**.
Also: the two Ipopt R_stat cells (1.7e10, 2.8e1) existed in no archived
file. **RESOLVED 2026-08-15**: certify.jl extended with the two IPOPT rows
(uncapped solves; R_stat at IPOPT's own terminal point and multipliers).
On **Linux x86_64 (PACE)** every paper cell regenerates exactly:
no-relax Feasible_Point_Found / 6 it / 2.982e14 / 4.123e-4 /
**R_stat 1.658e10**; default Error_In_Step_Computation / 27 it / 1.218e4 /
1.152e-4 / **R_stat 2.803e1**. The paper's Ipopt cells are CONFIRMED as
Linux values. Caveat discovered: IPOPT's terminal behavior here is
floating-point-environment sensitive — on the current macOS-ARM env the
no-relax arm instead exits Solve_Succeeded at 10 it with ‖y‖ ≈ 1.2e4
(deterministic per environment; the Aug-12 Manifest re-resolve already
flipped it locally vs the Aug-4 archive). The ISMFD row is identical on
every platform. certify.log now carries a platform stamp; the canonical
artifact is the PACE log. Drop-in footnote for the paper (attach to the
Ipopt sentence or the tab:drink caption):

```latex
\footnote{The \textsc{Ipopt} rows were computed on Linux x86\_64
(\texttt{Ipopt.jl}~1.14.1) and regenerate exactly on that platform via
\texttt{scripts/waternet/certify.jl} in our replication package.  Because
the multiplier set at the solution is unbounded, \textsc{Ipopt}'s
terminal multiplier is sensitive to the floating-point environment: on
macOS-ARM, for example, the run without bound relaxation instead
terminates successfully with $\|y\|_\infty\approx 1.2\times10^{4}$ --- a
different point of the same unbounded multiplier set.  The \ISMFD{} row
is identical to all displayed digits on both platforms.}
```

### A3b. z-recovery convention — VALIDATED (2026-08-16)
The waternet z-recovery (z = (grad f + J'y)_+) is the exact minimizer of
the stationarity residual over z >= 0 (componentwise argument), so
ISMFD's R_stat = 4.6e-11 is the tightest possible value given its y, and
its recovered z passes complementarity (4.5e-8). Fairness check run on
PACE (ipopt_recovered_z.jl): granting IPOPT the same recovery gives
no-relax R_stat 1.66e10 -> 2.2e8 with recovered-z complementarity
1.3e+08 (irredeemable under every convention); default R_stat 28 -> 0
but with comp 5.8e-5 (its own returned certificate is inconsistent at
magnitude 28, its exit is Numerical_Error, and h1 is 1.2e-4 off).
Table convention stands: each method's row grades the certificate it
returns; ISMFD's recovery is forced (no returned z) and validated by
the separate complementarity check. Keep this note for referee replies.

### A4. CUTEst table GN-fo — WRONG vs archive; whole table provisional (moderate)
Paper: GN-fo 284 (82.6%), and "net gains of three, five, and eleven".
The archived campaign, `results/README.md:19`, and
`check_derived_outputs.py` all pin **GN-fo = 286** (⇒ net gains
"three, THREE, and eleven"). No archived campaign produces 284.
ALL six numbers come from the superseded scaled-protocol campaign and must
be regenerated from the running PACE 1-norm unscaled campaign before
submission. "Rescues more than breaks" holds on the archive
(PG 6/3, GN 7/4, PL 11/0) — recheck after PACE.

### A5. QCQP m — WRONG for the convex family (critical)
Frozen convex instances: **m=9** (objective + 8 general + ball;
`dump_all_instances.py`, Boob's own Table-3 setting `test_l1qcqp.py:67`).
Nonconvex: m=10 (9 general + ball). Paper says m=10 for both.
Drop-in LaTeX (replaces "We set $\alpha=1$, $R_{\mathrm{ball}}=\sqrt{20}$,
$m=10$, corresponding to nine general quadratic constraints and one ball
constraint."):

```latex
We set $\alpha=1$ and $R_{\mathrm{ball}}=\sqrt{20}$.  The convex
instances have $m=9$ quadratic constraints (eight general quadratic
constraints plus one ball constraint) and the nonconvex instances
$m=10$ (nine general plus one ball), matching the instance generator
of \cite{Boob2024}.
```

Single merged footnote covering ALL Boob-paper-vs-Boob-code deviations
(m, convex D range, nonconvex D range) — attach at the end of the
generation paragraph. Verified against arXiv 2205.08011 §8.1 (p. 32):
paper says "We fix m = 10", D entries "uniformly distributed in between
[0, 100]", nonconvex P_i "generated in the same manner"; code uses
m=9 convex / m=10 ncvx, U(0.001,100) convex, U(1,1000) ncvx. All other
§8.1 details (b=10e+v, c=-10, r=sqrt(20), alpha=1, density 0.01 with
U[0,1] entries, S=10I, x0=0, PSD wording) agree paper-vs-code.

```latex
\footnote{The instance description in \cite[Section~8.1]{Boob2024}
differs from the authors' implementation in two respects: the text fixes
$m=10$ for both variants and samples the diagonal entries uniformly from
$[0,100]$, whereas the implementation uses $m=9$ for the convex family
(eight general quadratic constraints plus the ball constraint), diagonal
entries from $[10^{-3},10^{2}]$ in the convex case, and from
$[1,10^{3}]$ in the nonconvex case.  We follow the implementation
throughout, so that our instances are drawn from the same distribution
as those underlying the results reported in \cite{Boob2024}; the exact
instances used here are included in our replication package.}
```

The displayed problem (general constraints $i=1,\dots,m-1$ plus the ball
as constraint $m$) stays correct once $m$ is per-variant. Caption edits:
tab:qcqp-cvx "with $m=10$" -> "with $m=9$ (eight general quadratic
constraints plus one ball)"; tab:qcqp-ncvx -> "with $m=10$ (nine general
quadratic constraints plus one ball)". Same edits in the repo's
`make_tables.py` caption strings so regenerated tables.tex agrees.

### A6. L_i "certified upper bound" — WRONG direction (moderate)
L_i is the ARPACK largest-magnitude Ritz value (k=1, tol=1e-3, no safety
factor) in both codebases — a Rayleigh quotient that approaches ‖Q_i‖₂
from BELOW: 292 of 525 matrices sit below the exact norm
(`results/qcqp/lmax_check.csv`, worst |relgap| 9.9e-9, 519/525 < 1e-10).
Replacement text (verified): authors' own routine, no inflation,
a-posteriori dense-eig agreement better than 1e-8 on every matrix of every
instance used; ISMFD does not use L_i.

### A7-RESOLUTION (2026-08-16): USER WAS RIGHT — FJ certification IS
attainable. P1 with termination=:fj, ε=1e-6, budget 200k exits
**FJ_success at iteration 15,160** (deterministic; reproduced twice;
same under old/new residual — no equalities). The relabel advice is
withdrawn; instead RE-ANCHOR the ISMFD row to the certified run:
Status "FJ certified" (genuine), ‖λ̄‖∞ = 5.0e-1 (unchanged),
λ̄0 = 6.9e-5 (was 6.2e-4 — stronger disclosure), F−F* = 7.2e-2
(was 1.3e-1), max_c = −1.0e-6 (was −1.6e-5). r_FJ at exit = 1.0e-6 = ε.
Housekeeping: add the certified P1 run to the shipped bqw scripts/
archive so the row regenerates; state ISMFD's BQW settings in the paper
(FJ termination at 1e-6). The "limited primal information" paragraph
gets STRONGER: even at a certified FJ point the objective gap is 7e-2.
Ipopt no-relax row fixes (re-anchor to shipped archive: 6.1e7, 7.6e-3,
+9.4e-12) still stand.

### A7. BQW table — status label and one sign (moderate) [SUPERSEDED — see resolution above]
(i) ISMFD status "FJ certified": the archived run is **MAX_ITER at 2000
iterations** under termination=:kkt; the small λ̄₀ = 6.2e-4 is an
interpretation, not a recorded certificate exit. Either rerun P1 with
`termination=:fj` for a genuine FJ exit, or relabel (e.g. "FJ trend at
iteration cap"). (ii) Ipopt no-relax max_i c_i = −3.7e-11 is supported by
neither archive: computed at the archived points it is **positive**
(+2.2e-11 bqw_examples / +9.4e-12 repo) — i.e. marginally infeasible,
which matters because the paper says positive = infeasible. (iii) The
5.1e7 multiplier is the bqw_examples archive; the repo archive has 6.1e7
(documented run-to-run variability on a KKT-empty problem) — consider
"~10⁷" or re-anchor. ISMFD numeric cells + Ipopt default row: verified OK.

## B. Incomplete disclosures (advisor's comment)

### B1. Initial M carry
Paper: M̂₀ = M_lower. Code: constructor sets the carry to **2·M_lower**
(`solver.jl:183`), so iteration 0 starts at 2·M_lower.
DECISION: change paper (recommended; code change would invalidate the
running PACE campaign) or change code and rerun.

### B2. Numerical safeguards not in the setup text
All verified at HEAD; each can change trajectories:
- Doubling search capped at **20 subproblem solves**; on exhaustion the
  iterate is forcibly routed to restoration (`solver.jl:862, 1381`).
- **Additive slack 1e-6** (`slack_abs`) on (3a) and (3c)
  (`solver.jl:884-885, 907-909`).
- **Cancellation waiver**: (3a) auto-passes when
  (|F_new|+|F_curr|)/|ΔF| > 1e12 (`solver.jl:887-890`).
- (3b) slack: **0 for CUTEst** (exact check), **1e-7 for QCQP**
  (driver settings); constructor default 1e-7.
- **M > 1e8 override**: (3b) replaced by a fixed 1e-6 tolerance
  (`solver.jl:917-919`) — active even in the exact-check CUTEst config.
- ζ guard is pred > **1e-14** (not > 0); halving floored at M_lower.
- Clarabel subproblem iteration cap 200; other Clarabel tolerances at
  package defaults; evaluation errors at trial points count as test
  failures and trigger doubling (`on_error=:inf`).
Suggested: one "numerical safeguards" paragraph in the setup — this is
exactly what the advisor's margin comment asks for.

**STATUS (2026-08-15): CLOSED BY USER DECISION — not included.** The
user declined both the full paragraph and a one-sentence pointer
("too detailed. No need at all"). Recorded here so the omission is a
documented choice, not an oversight. The drafted paragraph remains
above should the advisor or a referee request it; all facts in it stay
verified at the cited lines.

### B3. r_KKT definition
`compute_kkt_residual` uses include_h_feas=false: r_KKT measures
stationarity + complementarity only; equality feasibility is owned by the
separate ‖c⁺‖ ≤ ε_feas test (`solver.jl:686-689`). The paper's "r_fp at
rescaled multipliers" should say this. Threshold 1e-12 and the rescaling
formula: verified OK.

### B4. Waternet z
Only y comes from KKT rescaling; the bound multiplier z is reconstructed
as **z = (∇f + Jᵀy)₊** (certify.jl convention; older draft caption had it
right). Fix the sentence.

### B5. Waternet start count
Sweep = 56 starts TOTAL (50 random + 6 structured), one of which IS the
tabulated base start. Say "55 additional" or "56 including the tabulated
one".

### B6. QCQP generation paragraph
- Objective (i=0) drawn from the identical scheme incl. c₀ = −10; reported
  objectives include c₀ on both sides. State it.
- Nonconvex: the OBJECTIVE matrix is also shifted (Q₀ = P₀ − 10I) — text
  currently says only constraints are indefinite.
- "We generate five random instances" → "five instances produced by the
  instance generator released with [Boob et al.] (numpy seed 111 per
  dimension), shipped as .mat files with our code."
- Optional: nonzero entries of the sparse factor are U[0,1] (verified both
  codebases); orientation is literally AᵀDA (distributionally = VDVᵀ).
- Do NOT call the D_i ranges a "spectrum": convex Q_i are PSD and
  singular, ‖Q_i‖₂ up to 2.2e4 on the frozen set.

### B7. LCPG reference-implementation sentence
Accurate, but pin the artifact: the **LCPG class of `lcpg_qcqp.py`**
(η⁰_i = 1e-3·c_i(x⁰), δ_k = −η⁰/((k+1)(k+2))) — Boob's repo also contains
a standalone `lcpg()` with η⁰ = c(x⁰)+0.5 which is NOT what either his
Sec-8.1 campaign or our port uses. Subproblem tolerances: table runs used
lcpg_subtol = 1e-10 = ISMFD's Clarabel setting (verified), so the "same
solver tolerances" sentence is correct for the current campaign.

### B8. CUTEst selection sentence
Add the objective filter (SIF classification ≠ N — this removed the bulk
of the 578→352 cut) and say "free (non-fixed) variables".

## C. Code-side cleanup flags (no paper impact claimed)
- Stale comment `solver.jl:808-817` describes an infeasibility-coupled M
  floor that does not exist — delete/correct.
- Warn-exit carry: the clamp(M, M_lower, 1e12) at `solver.jl:986` is
  overwritten by the trust-region update running on a STALE ρ
  (`solver.jl:1439-1445`); the 1e12 clamp is effectively dead.
- Dead fields `eta_F`, `require_SO_better` (see A1).
- Stale "SOCP" docstring at `subproblem.jl:149-150` (it is a QP).

## D. Verified matches (spot list)
Clarabel 1e-10 both methods; warm-started ×2 doubling from
max(M_lower, M̂); ζ thresholds 0.1/0.9 with factors 2 / max(M_lower, M/2);
(3c) literal in 2-norms; pred/ζ formulas; CUTEst caps 50000 it / 3600 s,
params (0.1, 1e-3, 500), ε = (1e-4, 1e-5), x0 untouched (box-clamped only);
ProxLin objective literal (unsquared norm; α backtracked from 1e-3 —
companion detail); QCQP config (1e-6, 1e-3, 1000), x0=0, cap 1000,
certified = kkt ≤ 1e-4; b_i = 10e+v_i, c_i = −10, ball √20 unshifted,
density 0.01; BQW five additional feasible starts; waternet ε and Ipopt
options (footnote covers bound_relax_factor=0; acceptable_iter=99999 not
mentioned — minor).
