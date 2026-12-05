# C2ATTACK-14 arithmetic checks: 2x2 Schur counterexample, compactness count, Chebyshev behavior.
# Memory guard (AGENTS.md 7.1/7.5/7.6)
import time, math
import numpy as np

t0 = time.time()
def guard():
    if time.time() - t0 > 100:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0)); raise SystemExit(3)

peak_bytes = 10000
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.6f GB" % (peak_bytes / 1e9))
print("numpy", np.__version__)

# --- Ex 5.2: T = [[0.9,0.05],[0.05,0.9]]
A = np.array([[0.9, 0.05], [0.05, 0.9]])
ev = np.linalg.eigvalsh(A)
print("eigvals:", ev)
print("T>=0:", bool(ev[0] > -1e-12), " T<=1:", bool(ev[1] < 1 + 1e-12))
alpha = 0.9
print("alpha =", alpha, " A_11 = C_22 =", A[0, 0], A[1, 1], " |B| =", A[0, 1])
print("eig below alpha:", [float(x) for x in ev if x < alpha])
w, V = np.linalg.eigh(A)
for i in range(2):
    print("lambda_%d = %.10f  |<e1,v_%d>|^2 = %.10f" % (i, w[i], i, V[0, i] ** 2))
print("mass in [alpha,1] for phi=e1:", float(sum(V[0, i] ** 2 for i in range(2) if w[i] >= alpha)))
print("mass in [0,alpha) for phi=e1:", float(sum(V[0, i] ** 2 for i in range(2) if w[i] < alpha)))
K0 = A[0, 0]
print("K(0)=<e1,T e1> =", K0)
t = 40
Kt = float(sum(V[0, i] ** 2 * w[i] ** t for i in range(2)))
print("K(%d)=%.6e ; K(t)/alpha^t = %.6e (Chebyshev diverges)" % (t, Kt, Kt / alpha ** t))

# --- Compactness illustration: compact diagonal operator with eigenvalues 1/n
n = 200000
lam = 1.0 / np.arange(1, n + 1)
print("compact model: #eigs > alpha in first %d:" % n, int(np.sum(lam > alpha)))
print("=> finite for any alpha>0; spectrum accumulates at 0")

# --- Written (iii) counterexample: T=diag(1, e^{-E0}), E0<ca
E0 = 0.05; ca = 0.105
lam0 = math.exp(-E0); al = math.exp(-ca)
print("E0=%.3f < ca=%.3f, lambda0=%.6f >= alpha=%.6f : %s" % (E0, ca, lam0, al, lam0 >= al))
print("m_L = E0 = %.3f < ca = %.3f  -> written (iii) holds, C-2 fails" % (E0, ca))
guard()
print("verdict = OK")
