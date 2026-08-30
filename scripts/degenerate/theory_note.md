# Theory note (v2): bounded multipliers under MFCQ failure

Revision of v1 after two developments: (a) the cubic parallel-equality
counterexample showed that every *pointwise* condition — including
"all active gradients nonzero at x\*" — is insufficient; (b) the
uniform-core-stability argument gives a provable supply-side theorem.
Everything here separates three labels: **proved**, **empirical**, **open**.

## 0. Setting and conventions (verified against the implementation)

min f(x) s.t. c_I(x) ≤ 0, c_E(x) = 0, x ∈ X = [l, u], data C¹.
Λ(x\*) = KKT multiplier set. ISMFD reports κ-normalized Fritz–John
multipliers λ̄ = (λ̄₀, λ̄_I, λ̄_E) ∈ compact Λ̄; from the implemented
normalization (subproblem simplex λ₀ + Σλ_I = 1, κ = 1 + ‖λ_E‖₁),
a KKT branch y corresponds to

    λ̄₀(y) = 1 / (1 + Σ y_I + ‖y_E‖₁),   i.e.   m(y) := Σ y_I + ‖y_E‖₁ = 1/λ̄₀ − 1
(κ = 1 + ‖λ_E‖₁ per paper eq. (6); the code was aligned to this on 2026-08-14).

FJ residual r(x, λ̄) = max(R₁, R₂) as in `src/solver.jl`. By Gauvin
(Math. Programming 12 (1977) 136–138), at a local minimum Λ(x\*) is
nonempty and bounded ⟺ MFCQ; the regime of interest is Λ(x\*) nonempty
and unbounded (Tier II) or empty (Tier III).

## 1. The λ̄₀ witness — PROVED

**Proposition 1.** If x_k →_K x̄, r(x_k, λ̄ᵏ) →_K 0, feasibility →_K 0 and
λ̄₀ᵏ ≥ ε > 0 on K, then x̄ is a KKT point, yᵏ = λ̄ᵏ/λ̄₀ᵏ satisfies
‖yᵏ‖∞ ≤ 1/ε, and every accumulation point of yᵏ is a KKT multiplier at x̄.
*Proof:* compactness of Λ̄, continuity, and positive homogeneity of N_X. ∎

**Corollary 1.** Λ(x̄) = ∅ ⟹ every certifying sequence has λ̄₀ᵏ → 0.
(The collapse on Tier-III instances is forced, not solver behavior.)

**Corollary 2 (single iterate).** r ≤ δ and λ̄₀ ≥ ε at a stopping point ⟹
y = λ̄/λ̄₀ is a (δ/ε)-approximate KKT certificate with ‖y‖∞ ≤ 1/ε.
λ̄₀ is definitionally a reparametrization of the certificate size (m above),
so "λ̄₀ bounded below ⟺ multiplier bounded" carries no content by itself;
the content of this note is in §2–§3: when bounded certificates *exist*
along the trajectory, and whether the solver *attains* them.

## 2. Uniform core stability — the corrected sufficient condition

**Definition (certifying core).** At an iterate x_k, a *core* is a chosen
column matrix A_k whose columns are active constraint gradients ∇c_i(x_k)
and active bound normals ±e_j, together with a sign-feasible y solving the
stationarity system A_k y = b_k, where b_k = −∇f(x_k) (up to the residual
band in use). σ_min(A_k) denotes its smallest singular value.

**Definition (sign margin).** The core has margin δ₀ > 0 if its one-sided
components (inequality and bound multipliers) satisfy y_i ≥ δ₀ or are
identically zero on the branch.

**Definition (uniform core stability, UCS).** Along a convergent
trajectory {x_k}: there exist a core selection A_k, constants σ > 0,
δ₀ > 0, B < ∞ with

    σ_min(A_k) ≥ σ,   ‖b_k‖ ≤ B,   sign margin ≥ δ₀,   for all large k.

**Proposition 2 (supply side) — PROVED (with the margin patch).**
Under UCS, for all large k the ε-KKT certificate set at x_k contains a
multiplier with

    ‖yᵏ‖ ≤ (B + o(1)) / σ .

*Proof sketch.* The unconstrained minimum-norm solution of A_k y = b_k is
A_k† b_k with ‖A_k†‖ = 1/σ_min(A_k) ≤ 1/σ. The pseudoinverse solution need
not respect sign constraints; the margin δ₀ at the limit plus continuity of
A_k, b_k lets the signed components absorb an O(‖x_k − x̄‖) perturbation
while remaining feasible, at an o(1) cost in the bound. ∎

**Why "uniform" is essential — the cubic counterexample.**
min x₁ + ½x₂² s.t. x₁ + x₂³ = 0, x₁ − x₂³ = 0 (box [−1,1]²).
Both gradients are nonzero everywhere (norm ≥ 1), and *at x\* = 0 a
pointwise stable core exists* (the single column (1,0) certifies
∇f(x\*) = (1,0) with y = −1, σ_min = 1). But along any approach with
x₂ = t, ∇f = (1, t) has an x₂-component that one column cannot produce;
the two-column core has σ_min(A_k) = √18·t² → 0, and the forced growth

    ‖yᵏ‖ ≳ ‖b_k‖/σ_min(A_k)  gives  y₁ − y₂ ≈ −1/(3t)

— confirmed numerically to three digits at the ISMFD iterates
(−29.4 measured vs −29.5 predicted at t = 0.0113), with the offline dual
diagnostics reporting Q ≈ 1: the solver attains the *optimal* (forced)
rate. Hence: nonvanishing gradients ⇏ bounded multipliers; pointwise core
stability at x\* ⇏ bounded multipliers; UCS is the correct hypothesis.
Equivalently, in directional form: UCS fails exactly when the ratio
|∇f(x)ᵀd| / ‖A(x)ᵀ-representable component‖ diverges along a blind
direction d (here d = e₂, ratio ~ 1/(6|t|)).

**Hierarchy.** LICQ ⟹ MFCQ ⟹ all active gradients nonzero (each strict).
"All active gradients nonzero" is *not* a constraint qualification
(c37: satisfied, yet Λ = ∅) and, by the cubic, not sufficient for bounded
trajectories either. UCS is a trajectory condition, not a pointwise CQ;
its pointwise-at-x\* restriction is our certifier's C6 check
(σ_min of the core ≥ 10⁻⁶ with positive sign margin). Vanishing-gradient
rows are the "degenerate constraints" of the Izmailov–Solodov 2-regularity
literature; UCS excludes leaning on them without forbidding their presence.

## 3. Status ledger

**Proved.** Propositions 1–2, Corollaries 1–2; instance-wise impossibility
for product q ≥ 2 (rate mismatch); forced growth rate for the cubic.

**Empirical (zero exceptions unless noted).**
* Demand side: among converged runs on instances whose cores satisfy the
  pointwise C6 check and (where inspected) UCS, ISMFD's reported dual
  tracked the bounded branch in 33/34 cases (Q ≈ 1); the exception (P6_3)
  parked on a vanishing row's free dual axis — a valid certificate,
  disclosed by λ̄₀ = 3×10⁻⁴, with the bounded branch present at the same
  iterate (diagnostics: λ̄₀_max = 0.667, m_min = 0.50).
* Where UCS fails, ISMFD attains the forced-optimal growth (cubic, Q ≈ 1)
  or reports FJ collapse (product q ≥ 2, Tier III) — never a false success.
* Convergence itself can fail by the M-lock mechanism (opposing pair over
  an equality core, 13/13 reproducible) — orthogonal to certificate theory.

**Open.** The dual-selection theorem: *UCS + convergence ⟹ the reported
normalized dual satisfies λ̄₀ ≥ c > 0 along a certifying subsequence.*
Proposition 2 supplies the bounded branch; what is missing is that the
subproblem dual dynamics select it. P6_3 shows selection can fail on a
degenerate free axis even when supply is perfect; the empirical rate is
33/34. Ruled out as full explanations: PL error bounds, CRCQ, pointwise
core stability.

## 4. Instance ledger for the UCS hypothesis

* Satisfy UCS (bounded cores all the way in): the 48 stable-core positives
  (by construction; C6 + smoothness), waternet family, opposing/tangency/
  redundant/network first-generation families, E5/E7 types. All converged
  runs bounded.
* Violate UCS while satisfying every pointwise condition: the cubic
  parallel-equality family (σ_min ~ t² → 0). Multiplier growth forced,
  rate attained.
* No certifying core at any nearby point: product q ≥ 2, Tier III — FJ
  collapse forced (Corollary 1 / rate argument).
