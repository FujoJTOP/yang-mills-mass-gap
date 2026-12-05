"""P3 step 2b: 4-link single-plaquette gauge-invariant 2x2 block, corrected.

The first attempt built |1> from a guessed vertex pairing (delta / eps).  Both are
wrong because the plaquette operator contains two DAGGERS (U3^dag, U4^dag) which
reverse the index order, so the vertex pairing is not a plain delta on (n_i, m_{i+1}).

Correct, convention-free construction:
    |0> = all four links in j=0                       (unique)
    |1> = q_P|0> / ||q_P|0>||                          (q_P is gauge invariant, |0> is
                                                        invariant => q_P|0> is invariant;
                                                        <0|q_P|0> = 1/2 int tr U_P = 0 so
                                                        |1> is orthogonal to |0>)
The gauge-invariant subspace is 2-dimensional (even-subgraph count = 2 for one
plaquette), so {|0>,|1>} is an orthonormal basis of it and the block is exact.

Then  K = exp(beta q_P) on that block,  M_f = diag(1, c^4),  T = M_f K M_f.
"""
import os, time
import numpy as np
import scipy.sparse as sp
from scipy.linalg import expm
from scipy.special import ive

t0 = time.time()
print("=== SUB-MODEL GATE (single plaquette, 4 links; NOT a 3D spatial lattice) ===")
print("[S-1] links=4  [S-2] plaquettes=1  [S-3] d(jm=1)=5  [S-4] pre-constraint dim=5^4=625")
EST = 0.05e9
print("EST PEAK: %.2f GB" % (EST / 1e9))
assert EST < 3e9
BETA = float(os.environ.get("P3_BETA", "2.5"))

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
qP = sp.csr_matrix((dl ** 4, dl ** 4))
for p in (-1, 1):
    for q in (-1, 1):
        for r in (-1, 1):
            for s in (-1, 1):
                qP = qP + sp.kron(sp.kron(sp.kron(U[(p, q)], U[(q, r)], format="csr"),
                                          Ui[(r, s)], format="csr"), Ui[(s, p)], format="csr")
qP = (0.5 * qP).tocsr()
print("[build] q_P on 5^4 ; nnz=%d ; |q-q^T|max=%.1e"
      % (qP.nnz, abs(qP - qP.T).max() if (qP - qP.T).nnz else 0.0))

v0 = np.zeros(dl ** 4); v0[0] = 1.0
w1 = qP @ v0
n1 = float(np.linalg.norm(w1))
print("[states] <0|q_P|0> = %.3e (= 1/2 int tr U_P, must be 0)" % float(v0 @ w1))
print("[states] ||q_P|0>|| = %.12f  (nonzero => |1> := q_P|0>/norm)" % n1)
assert n1 > 1e-8
v1 = w1 / n1
V = np.stack([v0, v1], axis=1)
M = V.T @ (qP @ V)
M = 0.5 * (M + M.T)
print("\n[block] q_P on span{|0>,|1>}:")
print(np.array2string(M, precision=12))
ev_q = np.linalg.eigvalsh(M)
print("[block] q_P eigenvalues = %s ;  trace = %.12f  (tr q_P on 625 dims = %.3e)"
      % (np.array2string(ev_q, precision=12), float(np.trace(M)), float(qP.diagonal().sum())))
print("[check] <1|q_P|1>^2 + <0|q_P|1>^2 = %.12f  (= ||q_P v1||^2, norm check)"
      % (M[1, 1] ** 2 + M[0, 1] ** 2))

K = expm(BETA * M)
c = ive(2, BETA) / ive(1, BETA)
Mf = np.diag([1.0, c ** 4])
T = Mf @ K @ Mf
print("\n[block] K = exp(beta q_P), beta=%.3f:" % BETA)
print(np.array2string(K, precision=12))
print("[block] M_f = diag(1, c^4) with c=I_2/I_1(%.2f)=%.12f -> %.12f" % (BETA, c, c ** 4))
print("[block] T = M_f K M_f:")
print(np.array2string(T, precision=12))
ev = np.sort(np.linalg.eigvalsh(0.5 * (T + T.T)))[::-1]
print("[block] eigenvalues of T = %s" % np.array2string(ev, precision=12))
if ev[1] > 0:
    print("[block] lam2/lam1 = %.6e ;  m a = ln(lam1/lam2) = %.6f"
          % (ev[1] / ev[0], np.log(ev[0] / ev[1])))
np.savez(os.path.join("research", "cf", "_p3_block_data.npz"),
         qP_block=M, K_block=K, Mf=Mf, T_block=T, ev=ev,
         beta=np.array([BETA]), c_half=np.array([c]), norm_qP_v0=np.array([n1]))
print("\n[dumped] research/cf/_p3_block_data.npz\n[DONE %.1fs]" % (time.time() - t0))
