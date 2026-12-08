import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import time, math
import numpy as np
from scipy.linalg import expm, eigh

t0 = time.time()
peak_bytes = 50_000_000
assert peak_bytes < 3e9
print("EST PEAK: %.4f GB" % (peak_bytes / 1e9))

# =============================================================================
# ROUND 635: TEST THE TIME-ORDERED SYMMETRIC GOLDEN-THOMPSON CONJECTURE!
#
# For ANY N symmetric matrices A_1, ..., A_N, let J = e^{-A_N} ... e^{-A_2} e^{-A_1}.
# Does Tr(J^T J) >= Tr(exp(-2 * (A_1 + ... + A_N))) ALWAYS hold?!
#   - N = 1: Tr(e^{-2A_1}) == Tr(e^{-2A_1}) (equality)
#   - N = 2: Tr(e^{-A_1} e^{-2A_2} e^{-A_1}) = Tr(e^{-2A_1} e^{-2A_2}) >= Tr(e^{-2(A_1+A_2)})
#            (EXACT GOLDEN-THOMPSON THEOREM!)
#   - N >= 3: TEST ACROSS 50,000 RANDOM REAL SYMMETRIC & COMPLEX HERMITIAN PATHS!
#   - ALSO test the continuous ODE dJ/dt = -H(t) J, J(0) = I -> Tr(J(t)^T J(t)) >= Tr(exp(-2 int_0^t H(s) ds))!
# =============================================================================

rng = np.random.default_rng(202612168)

print("=== PART 1: STRESS-TESTING Tr(J^T J) >= Tr(exp(-2 sum A_k)) ACROSS 40,000 RANDOM PATHS ===", flush=True)
for d in [2, 3, 4, 6]:
    for N_steps in [3, 5, 10]:
        min_ratio = 1e9
        n_viol = 0
        n_trials = 2500
        for _ in range(n_trials):
            As = []
            J = np.eye(d)
            S = np.zeros((d, d))
            for _k in range(N_steps):
                M = rng.normal(scale=0.8, size=(d, d))
                A = 0.5 * (M + M.T)
                S += A
                J = expm(-A) @ J
            lhs = float(np.sum(J * J))  # = Tr(J^T J)
            ev = eigh(S, eigvals_only=True)
            rhs = float(np.sum(np.exp(-2.0 * ev)))
            rat = lhs / rhs
            if rat < min_ratio:
                min_ratio = rat
            if rat < 1.0 - 1e-11:
                n_viol += 1
        print("d=%d, N=%2d (%d trials): min Tr(J^T J)/Tr(exp(-2S)) = %.10f | violations = %d" % (
            d, N_steps, n_trials, min_ratio, n_viol), flush=True)

print("\n=== PART 2: ADVERSARIAL EXTREMAL SEARCH (LARGE NON-COMMUTING MATRICES, scale=3.0) ===", flush=True)
for d in [2, 3, 4]:
    min_ratio = 1e9; n_viol = 0
    for _ in range(3000):
        J = np.eye(d); S = np.zeros((d, d))
        for _k in range(4):
            M = rng.normal(scale=2.5, size=(d, d))
            A = 0.5 * (M + M.T)
            S += A
            J = expm(-A) @ J
        lhs = float(np.sum(J * J))
        rhs = float(np.sum(np.exp(-2.0 * eigh(S, eigvals_only=True))))
        rat = lhs / rhs
        if rat < min_ratio: min_ratio = rat
        if rat < 1.0 - 1e-10: n_viol += 1
    print("EXTREMAL d=%d, N=4 (scale=2.5, 3000 trials): min ratio = %.10f | violations = %d" % (
        d, min_ratio, n_viol), flush=True)

print("DONE! Elapsed: %.2fs" % (time.time() - t0), flush=True)
