"""C2R-6 self-check: the a_1 formula from K(0..3), and the L_t=4 contamination.

[a] random N-atom measures: a_0, b_0^2, a_1 from the K(j)=sum_n w_n (1-t_n)^j
    must equal the Stieltjes/Jacobi coefficients of the t-measure.
[b] same, but with K(3) replaced by K(1) (which is what a periodic L_t=4 window
    forces): the resulting a_1 is WRONG unless the measure is 2-atomic.
"""
import numpy as np
from scipy.linalg import eigh_tridiagonal

def tri_eigvals(d, e):
    return np.asarray(eigh_tridiagonal(np.asarray(d, float), np.asarray(e, float),
                                       eigvals_only=True), float)

def jacobi(x, w, n):
    x = np.asarray(x, float); wn = np.asarray(w, float); wn = wn / wn.sum()
    p = np.ones_like(x); pprev = np.zeros_like(x)
    a = []; bb = []; bprev = 0.0
    for k in range(n):
        ak = float(np.sum(wn * x * p * p)); a.append(ak)
        if k == n - 1:
            break
        r = (x - ak) * p - bprev * pprev
        bk = float(np.sqrt(max(np.sum(wn * r * r), 0.0))); bb.append(bk)
        if bk < 1e-290:
            break
        pprev = p; p = r / bk; bprev = bk
    return np.array(a), np.array(bb)

def ab_a1_from_K(K):
    """C2R-2 推论 3.3 + C2R-6, exactly as implemented in _c2r3_three_numbers.py."""
    a0 = 1.0 - K[1] / K[0]
    b02 = (K[0] - 2.0 * K[1] + K[2]) / K[0] - a0 * a0
    m1 = K[0] - K[1]
    m2 = K[0] - 2.0 * K[1] + K[2]
    m3 = K[0] - 3.0 * K[1] + 3.0 * K[2] - K[3]
    num = m3 - 2.0 * a0 * m2 + a0 * a0 * m1
    den = m2 - a0 * a0 * K[0]
    return a0, b02, (num / den if abs(den) > 1e-14 else float("nan"))

rng = np.random.default_rng(11)
worst_a0 = worst_b = worst_a1 = 0.0
worst_a1_wrap = 0.0
ncase = 300
for _ in range(ncase):
    N = int(rng.integers(3, 7))
    t = np.sort(rng.uniform(0.05, 0.95, N))
    w = rng.dirichlet(np.ones(N) * 2.0)
    a, bb = jacobi(t, w, N)
    a0t, b02t = a[0], bb[0] ** 2
    a1t = a[1] if len(a) > 1 else float("nan")
    K = np.array([float(np.sum(w * (1.0 - t) ** j)) for j in range(4)])
    a0, b02, a1 = ab_a1_from_K(K)
    worst_a0 = max(worst_a0, abs(a0 - a0t))
    worst_b = max(worst_b, abs(b02 - b02t))
    worst_a1 = max(worst_a1, abs(a1 - a1t) / max(1.0, abs(a1t)))
    # periodic L_t=4 contamination: K(3) -> K(1)
    Kp = K.copy(); Kp[3] = Kp[1]
    _, _, a1p = ab_a1_from_K(Kp)
    worst_a1_wrap = max(worst_a1_wrap, abs(a1p - a1t) / max(1.0, abs(a1t)))

print("C2R-6 a_1 formula check over %d random N-atom measures (N in [3,6]):" % ncase)
print("  max |a_0(formula)  - a_0(Jacobi)|          = %.3e" % worst_a0)
print("  max |b_0^2(formula) - b_0^2(Jacobi)|       = %.3e" % worst_b)
print("  max rel.err |a_1(formula) - a_1(Jacobi)|   = %.3e" % worst_a1)
print("  with K(3):=K(1) (what L_t=4 forces): max rel.err a_1 = %.3e" % worst_a1_wrap)

# two-atom: even here K(3):=K(1) is NOT harmless -- the 2-atom measure does not make K(3)=K(1)
t = np.array([0.2, 0.8]); w = np.array([0.3, 0.7])
a, bb = jacobi(t, w, 2)
K = np.array([float(np.sum(w * (1.0 - t) ** j)) for j in range(4)])
Kp = K.copy(); Kp[3] = Kp[1]
print("\n  two-atom (t=0.2,0.8): a_0=%.12f b_0^2=%.12f a_1=%.12f ; K(3):=K(1) gives a_1=%.12f"
      % (a[0], bb[0] ** 2, a[1], ab_a1_from_K(Kp)[2]))
print("  (2-atomic: b_0^2=%.6f is NOT small, so a_1 is well conditioned -- yet the K(3):=K(1) swap still destroys it)" % (bb[0] ** 2))
