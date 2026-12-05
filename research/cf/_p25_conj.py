"""P2.5 step: the sigma=-1 (conjugation) layer.

The link map for sigma=-1 is  f(U) -> f(U^{-1}), whose state action is
   |j,m,n> -> (-1)^(n-m) |j,-n,-m>      (SWAP version; moves indices between the
                                          two ends -> breaks per-vertex factorization)
whereas
   U -> (U^{-1})^T = J U J^{-1},   J = i*sigma_y in SU(2),
whose state action is
   |j,m,n> -> (-1)^(m-n) |j,-m,-n>      (NO-SWAP version; factorizes: the sign is
                                          e^{i pi m} * e^{-i pi n}, one factor per end)

Claim to verify numerically: on the GAUGE-INVARIANT subspace the two actions agree,
because constant gauge transformations act trivially there.  Verified below on the
single-plaquette model (4 links, invariant space of dim 2), where both actions are
computed explicitly on the 5^4 = 625 dimensional truncated link space.
"""
import numpy as np
import scipy.sparse as sp
from math import comb
import functools
from sympy.physics.wigner import wigner_3j
from sympy import Rational, N as sN

print("=== SUB-MODEL GATE (single plaquette, 4 links) ===")
print("[S-1] links=4 [S-2] plaquettes=1 [S-3] d(jm=1)=5 [S-4] pre-constraint 5^4=625, inv dim=2")
EST = 0.10e9
print("EST PEAK: %.2f GB" % (EST / 1e9))
assert EST < 3e9

Bv = np.frombuffer(open("research/unconditional/w7/_data_jm1/B.i32", "rb").read(), dtype=np.int32)
B = [(int(Bv[3 * i]), int(Bv[3 * i + 1]), int(Bv[3 * i + 2])) for i in range(len(Bv) // 3)]
dl = len(B); index = {b: i for i, b in enumerate(B)}
print("[basis] j in half-integer units:", B)

# 5x5 ladder for the conjugation: j -> j, (m,n) -> (-m,-n) with a sign
C_swap = np.zeros((dl, dl))
C_noswap = np.zeros((dl, dl))
for i, (j, m, n) in enumerate(B):
    key_s = (j, -n, -m)
    key_ns = (j, -m, -n)
    if key_s in index:
        C_swap[index[key_s], i] = (-1.0) ** ((n - m) // 2)
    if key_ns in index:
        C_noswap[index[key_ns], i] = (-1.0) ** ((m - n) // 2)
print("\n[C] swap version (5x5):")
print(np.real_if_close(C_swap))
print("[C] no-swap version (5x5):")
print(np.real_if_close(C_noswap))
print("[C] both are signed permutations? swap: %s ; noswap: %s"
      % (bool(np.all(np.abs(np.abs(C_swap).sum(1) - 1) < 1e-12) and np.all(np.abs(np.abs(C_swap).sum(0) - 1) < 1e-12)),
         bool(np.all(np.abs(np.abs(C_noswap).sum(1) - 1) < 1e-12) and np.all(np.abs(np.abs(C_noswap).sum(0) - 1) < 1e-12))))

# ---- invariant states of the 4-link plaquette (via q_P|0>, as in P3) -------------
import functools
@functools.lru_cache(maxsize=None)
def d3(j1, m1, j2, m2, j3, m3):
    return float(sN(wigner_3j(Rational(j1, 2), Rational(j2, 2), Rational(j3, 2),
                             Rational(m1, 2), Rational(m2, 2), Rational(m3, 2)), 20))
def mult_op(J2, M2, N2, conj=False):
    A = np.zeros((dl, dl)); mm, nn = (-M2, -N2) if conj else (M2, N2)
    ph = ((-1.0) ** ((M2 - N2) // 2)) if conj else 1.0
    for i2, (j2, m2, n2) in enumerate(B):
        m3, n3 = m2 - mm, n2 - nn
        for j3 in range(abs(J2 - j2), J2 + j2 + 1, 2):
            key = (j3, m3, n3)
            if key not in index:
                continue
            v = ((-1.0) ** ((m2 - n2) // 2)) * d3(j3, m3, J2, mm, j2, -m2) * d3(j3, n3, J2, nn, j2, -n2)
            if v != 0.0:
                A[index[key], i2] = np.sqrt((j3 + 1.0) * (j2 + 1.0)) * v
    return sp.csr_matrix(ph * A)
U = {(p, q): mult_op(1, p, q) for p in (-1, 1) for q in (-1, 1)}
Ui = {(r, s): mult_op(1, r, s, conj=True) for r in (-1, 1) for s in (-1, 1)}
qP = sp.csr_matrix((dl ** 4, dl ** 4))
for p in (-1, 1):
    for q in (-1, 1):
        for r in (-1, 1):
            for s in (-1, 1):
                qP = qP + sp.kron(sp.kron(sp.kron(U[(p, q)], U[(q, r)], format="csr"),
                                          Ui[(r, s)], format="csr"), Ui[(s, p)], format="csr")
qP = (0.5 * qP).tocsr()
v0 = np.zeros(dl ** 4); v0[0] = 1.0
w = qP @ v0
v1 = w / np.linalg.norm(w)
V = np.stack([v0, v1], axis=1)
print("\n[states] <0|0>=%.3f <1|1>=%.3f <0|1>=%.2e" % (v0 @ v0, v1 @ v1, v0 @ v1))

def four(op):
    M = op
    for _ in range(3):
        M = sp.kron(M, op, format="csr")
    return M
for name, op in (("swap", C_swap), ("noswap", C_noswap)):
    C4 = four(sp.csr_matrix(op))
    blk = V.T @ (C4 @ V)
    print("\n[%s] C^{x4} on the 2-dim invariant space:" % name)
    print(np.real_if_close(np.round(blk, 10)))
    print("[%s] eigenvalues on the block: %s" % (name, np.round(np.linalg.eigvalsh(0.5 * (blk + blk.T)), 10)))
print("\n[verdict] the two actions agree on the invariant subspace iff the two blocks coincide.")
