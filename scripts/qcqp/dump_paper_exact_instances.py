"""
Generate the paper-setting QCQP instances, following the text of [Boob2025]
(Section 8.1, see docs/references.bib) exactly rather than the authors'
implementation (obtained from the authors on request):

  * m = 10 constraints for BOTH variants: 9 general quadratic + the ball
    (each instance also carries the quadratic objective, so 11 matrices)
  * D diagonal entries uniform on [0, 100] for BOTH variants
    (convex:  Q_i = A^T D A, A sparse density 0.01, nonzeros U[0,1];
     nonconvex: P_i by the same construction, then Q_i = P_i - 10 I for
     the objective and the 9 general constraints; ball unshifted)
  * b_i = randn + 10, c_i = -10, ball (I, 0, -10) => ||x|| <= sqrt(20)

These instances back the paper's QCQP tables (results/qcqp/cells_paper).
The authors' implementation instead uses m = 9 (convex; 10 nonconvex),
D ~ U[0.001, 100] (convex) and D ~ U[1, 1000] (nonconvex); those instances
live in instances_boob / instances_boob_ncvx and back the code-setting
cells.

Reproducibility: numpy seed 111, re-seeded per (variant, dimension), the
5 instances drawn sequentially -- reruns are bit-exact.
"""
import os
import numpy as np
import scipy.sparse
from scipy.sparse import rand, diags
from scipy.io import savemat

M = 10                       # paper: "We fix m = 10" (both variants)
EIG = (0.0, 100.0)           # paper: "uniformly distributed in between [0, 100]"
SHIFT = 10.0                 # paper: S_i = 10 I (nonconvex)
DIMS = [500, 1000, 2000, 3000, 4000]
REP = 5
DENSITY = 0.01


def gen_paper_cvx(d):
    """Convex variant, paper text: Q[0..M-1] by the sparse construction with
    D ~ U[0,100]; Q[M] = ball."""
    Q = [None] * (M + 1)
    b = [None] * (M + 1)
    c = np.zeros(M + 1)
    for i in range(M):
        A = rand(d, d, density=DENSITY, format='csr')
        dd = np.random.uniform(EIG[0], EIG[1], size=d)
        Q[i] = A.transpose().dot(diags(dd, 0, format='csr')).dot(A)
        b[i] = np.random.randn(d) + 10
        c[i] = -10
    Q[M] = scipy.sparse.eye(d, format='csr')
    b[M] = np.zeros(d)
    c[M] = -10
    return Q, b, c


def gen_paper_ncvx(d):
    """Nonconvex variant, paper text: P_i 'in the same manner', S_i = 10 I
    applied to objective + general constraints (ball unshifted)."""
    Q, b, c = gen_paper_cvx(d)
    I10 = SHIFT * scipy.sparse.eye(d, format='csr')
    for i in range(M):                     # 0..M-1: objective + 9 general
        Q[i] = Q[i] - I10
    return Q, b, c


def dump(outdir, gen, seed):
    # Both variants use seed 111, mirroring the reference implementation
    # (both of Boob's campaign scripts call np.random.seed(111)).  Since the
    # paper-text D range is IDENTICAL for the two variants, the shared seed
    # makes this a PAIRED design: each nonconvex instance is exactly the
    # corresponding convex instance with 10 I subtracted from the objective
    # and general-constraint matrices, so convex-vs-nonconvex differences
    # are attributable to the -10 I shift alone.
    os.makedirs(outdir, exist_ok=True)
    for n in DIMS:
        np.random.seed(seed)               # per-dim
        for r in range(REP):
            Q, b, c = gen(n)
            data = {"m": M, "b": np.vstack(b), "c": c}
            for i, Qi in enumerate(Q):
                data[f"Q{i}"] = Qi
            savemat(os.path.join(outdir, f"inst_n{n}_k{r}.mat"), data)
        print(f"{outdir}: n={n} dumped {REP} instances "
              f"({M} constraints = 9 general + ball)", flush=True)


import sys

if __name__ == "__main__":
    which = sys.argv[1] if len(sys.argv) > 1 else "both"
    if which in ("both", "cvx"):
        dump("instances_paper_cvx", gen_paper_cvx, 111)
    if which in ("both", "ncvx"):
        dump("instances_paper_ncvx", gen_paper_ncvx, 111)
    print("PAPER-EXACT-DUMP-DONE", flush=True)
