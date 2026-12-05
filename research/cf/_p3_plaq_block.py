"""P3 step 2: the 4-link single-plaquette gauge-invariant 2x2 block, computed
explicitly in the 625-dimensional truncated link space (jm=1), NOT asserted.

Link basis (from the w7 dump, identical reconstruction verified in step 1):
    idx 0        : j=0            (1 state)
    idx 1..4     : j=1/2, (m,n) in {-1,+1}^2 in the order (-1,-1),(-1,1),(1,-1),(1,1)

Plaquette operator:
    q_P = (1/2) tr(U1 U2 U3^dag U4^dag)
        = (1/2) sum_{p,q,r,s} (U1)_pq (U2)_qr (U3^dag)_rs (U4^dag)_sp
Invariant states (one per j, all four links equal):
    |j=0>  : all four links in state 0
    |j=1/2>: T = eps(n1,m2) eps(n2,m3) eps(n3,m4) eps(n4,m1)   (vertex singlet pairings)

Outputs: the 2x2 blocks of q_P, K=exp(beta q_P), M_f, and T = M_f K M_f.
"""
import os, time
import numpy as np
import scipy.sparse as sp
from scipy.linalg import expm

t0 = time.time()
print("=== SUB-MODEL GATE (single plaquette, 4 links; not a 3D spatial lattice) ===")
print("[S-1] links=4  [S-2] plaquettes=1  [S-3] d(jm=1)=5  [S-4] pre-constraint dim=5^4=625")
EST = 0.05e9
print("EST PEAK: %.2f GB" % (EST / 1e9))
assert EST < 3e9

from scipy.special import ive
BETA = 2.5

# ---------------------------------------------------------------- basis / ops
# reuse the reconstruction (identical to the dumped operator, verified in step 1)
Bv = np.frombuffer(open("research/unconditional/w7/_data_jm1/B.i32", "rb").read(), dtype=np.int32)
B = [(int(Bv[3 * i]), int(Bv[3 * i + 1]), int(Bv[3 * i + 2])) for i in range(len(Bv) // 3)]
dl = len(B)
from sympy.physics.wigner import wigner_3j
from sympy import Rational, N as sN
import functools
@functools.lru_cache(maxsize=None)
def d3(j1, m1, j2, m2, j3, m3):
    return float(sN(wigner_3j(Rational(j1, 2), Rational(j2, 2), Rational(j3, 2),
                             Rational(m1, 2), Rational(m2, 2), Rational(m3, 2)), 20))
index = {b: i for i, b in enumerate(B)}

def mult_op(J2, M2, N2, conj=False):
    A = np.zeros((dl, dl))
    mm, nn = (-M2, -N2) if conj else (M2, N2)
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

# ---------------------------------------------------------------- q_P on 625 dims
qP = sp.csr_matrix((dl ** 4, dl ** 4))
for p in (-1, 1):
    for q in (-1, 1):
        for r in (-1, 1):
            for s in (-1, 1):
                term = sp.kron(sp.kron(sp.kron(U[(p, q)], U[(q, r)], format="csr"),
                                       Ui[(r, s)], format="csr"), Ui[(s, p)], format="csr")
                qP = qP + term
qP = (0.5 * qP).tocsr()
print("[build] q_P on 5^4 = %d dims ; nnz = %d ; hermiticity |q-q^H|max = %.2e"
      % (qP.shape[0], qP.nnz, abs(qP - qP.T).max() if (qP - qP.T).nnz else 0.0))

# ---------------------------------------------------------------- invariant states
def to_idx(states4):
    """states4 = 4 indices in 0..4 -> index in the kron basis (link4 fastest)"""
    if False:
        pass
    return ((states4[0] * dl + states4[1]) * dl + states4[2]) * dl + states4[3]

v0 = np.zeros(dl ** 4); v0[to_idx((0, 0, 0, 0))] = 1.0

# j=1/2 block: basis index for (m,n): 1 + (mi*2 + ni) with mi=0 for m=-1, 1 for m=+1
def h_idx(m, n):
    return 1 + ((0 if m == -1 else 1) * 2 + (0 if n == -1 else 1))

# vertex invariant: the pair is (n of one link in V*, m of the next in V) -> delta, NOT eps
eps = np.eye(2)                              # delta[a,b], a=0 -> index -1, a=1 -> index +1
v1 = np.zeros(dl ** 4)
for a in range(2):
    for b in range(2):
        for c in range(2):
            for d in range(2):
                # n1=a, m2=b, n2=c, m3=d? -> use the 4 pairings explicitly
                pass
# T = eps(n1,m2) eps(n2,m3) eps(n3,m4) eps(n4,m1): free indices circulate
for m1 in range(2):
    for n1 in range(2):
        for m2 in range(2):
            for n2 in range(2):
                for m3 in range(2):
                    for n3 in range(2):
                        for m4 in range(2):
                            for n4 in range(2):
                                val = (eps[n1, m2] * eps[n2, m3] * eps[n3, m4] * eps[n4, m1])
                                if val == 0.0:
                                    continue
                                ii = to_idx((h_idx(-1 + 2 * m1, -1 + 2 * n1),
                                             h_idx(-1 + 2 * m2, -1 + 2 * n2),
                                             h_idx(-1 + 2 * m3, -1 + 2 * n3),
                                             h_idx(-1 + 2 * m4, -1 + 2 * n4)))
                                v1[ii] += val
v1 = v1 / np.linalg.norm(v1)
print("[states] |0> norm=%.12f   |1> norm=%.12f  (normalized);  <0|1>=%.2e"
      % (np.linalg.norm(v0), np.linalg.norm(v1), float(v0 @ v1)))

V = np.stack([v0, v1], axis=1)
M = V.T @ (qP @ V)
print("\n[block] q_P on span{|0>,|1>} (after normalizing both states):")
print(np.array2string(M, precision=12, suppress_small=False))
print("[block] q_P eigenvalues on the block = %s" % np.array2string(np.linalg.eigvalsh(M), precision=12))

K = expm(BETA * M)
print("\n[block] K = exp(beta q_P), beta=%.2f:" % BETA)
print(np.array2string(K, precision=12))
c = ive(2, BETA) / ive(1, BETA)
Mf = np.diag([1.0, c ** 4])
T = Mf @ K @ Mf
print("\n[block] M_f = diag(1, c^4), c=I_2/I_1=%.12f -> diag(1, %.12f)" % (c, c ** 4))
print("[block] T = M_f K M_f:")
print(np.array2string(T, precision=12))
ev = np.sort(np.linalg.eigvalsh(0.5 * (T + T.T)))[::-1]
print("[block] eigenvalues of T = %s" % np.array2string(ev, precision=12))
print("[block] ratio lam2/lam1 = %.6e ; m a = ln(lam1/lam2) = %.6f"
      % (ev[1] / ev[0], np.log(ev[0] / ev[1])))
print("[block] check: K - exp(beta*q_P) hermiticity %.2e ; T trace %.12f"
      % (float(np.abs(K - K.T).max()), float(np.trace(T))))
np.savez(os.path.join("research", "cf", "_p3_block_data.npz"),
         qP_block=M, K_block=K, Mf=Mf, T_block=T, ev=ev, beta=np.array([BETA]),
         c_half=np.array([c]))
print("\n[dumped] research/cf/_p3_block_data.npz\n[DONE %.1fs]" % (time.time() - t0))
