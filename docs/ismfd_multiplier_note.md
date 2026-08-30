# How ISMFD produces its multiplier estimates

Technical note, in the paper's notation. All formulas match the released
implementation (`src/solver.jl`, `src/subproblem.jl`) and the paper's
eq. (6)/(10); the water-network numbers are regenerable from
`scripts/waternet/certify.jl`, the suite numbers from
`results/degenerate/`.

## 1. Setting

Problem class: min f(x) + psi0(x) s.t. c_I(x) <= 0, c_E(x) = 0, x in X,
where X is a box and psi0 is a simple convex term (0 or alpha*||x||_1 in
the paper's experiments). ISMFD solves at each iterate a convex quadratic
subproblem (linearized constraints, proximal term (M/2)||d||^2) whose dual
solution is a Fritz-John (FJ) multiplier vector: an objective weight
lambda_0 together with constraint multipliers (lambda_I, lambda_E),
normalized on the simplex lambda_0 + sum_i lambda_{I,i} = 1 with
lambda_0, lambda_I >= 0 and lambda_E free. The solver therefore always
carries a genuine FJ certificate, even when no KKT multiplier exists.

## 2. The normalization chain

Step 1, raw subproblem duals: (lambda_0, lambda_I, lambda_E) on the
simplex above.

Step 2, kappa-normalization (paper eq. (6)): the reported normalized FJ
multipliers are

    lambda_bar = lambda / kappa,   kappa = 1 + ||lambda_E||_1,

so (lambda_bar_0, lambda_bar_I, lambda_bar_E) lives in a compact set.
lambda_bar_0 is the certificate's objective weight; for a KKT-scaled
vector it satisfies

    lambda_bar_0 = 1 / (1 + ||lambda_hat_I||_1 + ||lambda_hat_E||_1).

Step 3, KKT scaling: whenever lambda_bar_0 > 1e-12 the KKT-scaled
multipliers of the paper are

    lambda_hat_I = lambda_I / lambda_0,
    lambda_hat_E = lambda_E / lambda_0.

kappa cancels in the ratio, so lambda_hat is invariant to the normalization
convention; only lambda_bar_0 itself depends on kappa. The identity

    ||lambda_hat_I||_1 + ||lambda_hat_E||_1 = 1/lambda_bar_0 - 1

converts every lambda_bar_0 value below into a multiplier-norm bound.

## 3. Why there are no bound multipliers

The box X is handled geometrically: the subproblem and the certificate
residual project onto X, so the bound constraints never carry explicit
multipliers. The paper's certificate is the fixed-point residual of
eq. (10),

    r_fp(w, 1, lambda_hat) = max{ ||w - prox(w - grad_x L)||,
                                  sum_i lambda_hat_i |c_i(w)| },

whose prox/projection absorbs the normal cone of X exactly. (An explicit
bound-dual reconstruction z = (grad f + J' lambda_hat)_+ appears only as
a diagnostic cross-check inside `scripts/waternet/certify.jl`; it is not
part of the paper's reported quantities.)

## 4. The lambda_bar_0 disclosure principle

If the FJ residual and the infeasibility tend to zero along a
subsequence while lambda_bar_0 >= eps > 0, the limit is a KKT point and
||lambda_hat||_1 <= 1/eps - 1. Conversely, if the KKT multiplier set at
the limit is empty, lambda_bar_0 -> 0 is forced. So lambda_bar_0 is a
built-in disclosure device: a healthy value certifies bounded KKT
multipliers, and a collapsing value announces that only abnormal (FJ)
certificates exist.

ISMFD does not minimize any norm of the multipliers; the subproblem's
dual face at the terminal iterate determines which FJ vector is
returned. The paper's appendix theorem gives sufficient conditions
(a strict limiting certificate plus uniform surjectivity of the
certifying core) under which the maximum-lambda_bar_0 selection over
that face is provably bounded away from zero; see
`results/degenerate/README.md` for the instance-by-instance
verification.

## 5. Worked example: the drinking-water network

MFCQ fails at the optimum and the KKT multiplier set is an unbounded
ray. Values from the shipped `results/waternet/certify.log` (Linux
x86-64; the ISMFD row is platform-invariant):

    ISMFD: 3 iterations, lambda_bar_0 = 0.365273,
           ||lambda_hat_E||_inf = 0.585 (essentially the minimum-norm
           point of the ray), r_fp = 1.6e-7, |h1 - h1*| = 3.0e-11.
    Ipopt, bound_relax_factor = 0: Feasible_Point_Found after 6
           iterations, ||lambda_E||_inf = 3.0e14, shared r_fp = 2.2e8.
    Ipopt, default: Error_In_Step_Computation after 27 iterations,
           ||lambda_E||_inf = 1.2e4, shared r_fp = 3.1e-4.

The unbounded ray gives an interior-point method no anchor; where it
stops is uncontrolled (and platform-sensitive). ISMFD's normalized dual
face lands at the bounded branch reproducibly, and lambda_bar_0
simultaneously certifies the multiplier size.

## 6. Evidence beyond one example

On the 60-instance degenerate suite (`results/degenerate/`):

* 51 of 60 instances return a bounded certificate outright
  (lambda_bar_0 >= 0.05, i.e. ||lambda_hat||_1 <= 19), versus 27 of 60
  for Ipopt under a looser bound and identical conditions;
* the returned dual is a point of the dual face over which the paper's
  selection rule maximizes, so returned values lower-bound the selected
  certificate; the selection changes the verdict on exactly one
  instance (P6_3: returned 3e-4, selected 2/3);
* where no KKT multiplier exists (Tier III), lambda_bar_0 collapses on
  every instance -- the honest report -- while Ipopt returns success
  statuses with duals up to 5.6e8;
* the trap families show the collapse can also occur when bounded
  multipliers exist but the certifying core degenerates along the
  trajectory; these fail the appendix theorem's surjectivity condition,
  exactly as the theorem requires.
