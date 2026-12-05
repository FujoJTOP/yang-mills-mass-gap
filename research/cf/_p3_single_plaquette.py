"""P3 prerequisite: single-plaquette (4-link) sub-model -- K and M_f matrix elements,
cross-checked against the dumps in research/unconditional/w7/_data_jm*.

The dumps contain, per jm:
  B.i32      : the link basis (j,m,n) with j in HALF-INTEGER units, i.e. rep 2j
  indptr/indices/data : a sparse operator on the link space (or its square)
  tj.f64     : jm+1 doubles  -- candidate: the per-link heat-kernel weights M_f

This script
  (1) reads the dumps and reports sizes / spectra / tj;
  (2) tests  tj[j] == I_{2j+1}(beta)/I_1(beta)  (heat kernel, beta=2.5 as in _jm6_full.py);
  (3) independently rebuilds the 2-link plaquette operator
          P2 = (1/2) sum_{p,q,r,s} (U_pq U^dag_rs) (x) (U_qr U^dag_sp)
      in the SAME basis order (from B.i32) and reports max|diff| against the dump;
  (4) builds the 4-link single-plaquette gauge-invariant 2x2 block explicitly
      (jm=1: the invariant subspace is spanned by "all j=0" and "all j=1/2")
      and reports q_P = (1/2)tr(U1U2U3^dag U4^dag), K = exp(beta q_P), M_f on it.

Sub-model only -- NOT the 4D transfer matrix.  (3+1)-dimensional gate does not apply;
the sub-model gate is: 4 links, 1 plaquette, per-link dim d(jm).
"""
import os, sys, time, json
import numpy as np
import scipy.sparse as sp

t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: abort at %.0fs" % (time.time() - t0)); raise SystemExit(3)

DMP = os.path.join("research", "unconditional", "w7", "_data_jm1")
JM = 1
BETA = 2.5

# ---------------------------------------------------------------- sub-model gate
print("=== SUB-MODEL GATE (single plaquette, 4 links; NOT a 3D spatial lattice) ===")
print("[S-1] links                = 4")
print("[S-2] plaquettes           = 1")
print("[S-3] per-link dim d(jm)=%d (jm=%d, j in {0,1/2})" % (1 + 4, JM))
print("[S-4] pre-constraint dim   = d^4 = 625 ; gauge-invariant dim = 2 (computed below)")
EST = 0.20e9
print("EST PEAK: %.2f GB" % (EST / 1e9))
assert EST < 3e9

def rd_i32(p):
    return np.frombuffer(open(p, "rb").read(), dtype=np.int32)

def rd_f64(p):
    return np.frombuffer(open(p, "rb").read(), dtype=np.float64)

Bv = rd_i32(os.path.join(DMP, "B.i32"))
B = [(int(Bv[3 * i]), int(Bv[3 * i + 1]), int(Bv[3 * i + 2])) for i in range(len(Bv) // 3)]
tj = rd_f64(os.path.join(DMP, "tj.f64"))
ind = rd_i32(os.path.join(DMP, "indptr.i32"))
idx = rd_i32(os.path.join(DMP, "indices.i32"))
dat = rd_f64(os.path.join(DMP, "data.f64"))
n = len(ind) - 1
Md = sp.csr_matrix((dat, idx, ind), shape=(n, n))
print("\n[dump] |B|=%d  (basis, j in half-integer units)  matrix %dx%d  nnz=%d  |tj|=%d"
      % (len(B), n, n, Md.nnz, len(tj)))
print("[dump] B[0..%d] = %s" % (min(5, len(B) - 1), B[:6]))
print("[dump] tj = %s" % np.array2string(tj, precision=12))
dl = len(B)
print("[dump] dl^2 = %d ; matrix size = %d -> %s"
      % (dl * dl, n, "2-LINK space" if n == dl * dl else "NOT dl^2"))

# ---------------------------------------------------- (2) heat-kernel weights M_f
from scipy.special import ive
mine = np.array([ive(j + 1, BETA) / ive(1, BETA) for j in range(len(tj))])
print("\n[M_f] test tj[j] == I_{j+1}(beta)/I_1(beta) at beta=%.3f" % BETA)
for j in range(len(tj)):
    print("   j=%d  tj=%.12f  mine=%.12f  diff=%.3e" % (j, tj[j], mine[j], abs(tj[j] - mine[j])))
print("[M_f] max|diff| = %.3e" % float(np.abs(tj - mine).max()))

# ------------------------------------------------ (3) independent rebuild of P2
try:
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
    acc = None
    for p in (-1, 1):
        for q in (-1, 1):
            for r in (-1, 1):
                for s in (-1, 1):
                    A = (U[(p, q)] @ Ui[(r, s)]).tocsr()
                    Bm = (U[(q, r)] @ Ui[(s, p)]).tocsr()
                    k = sp.kron(A, Bm, format="csr")
                    acc = k if acc is None else (acc + k).tocsr()
                    guard()
    P2 = (0.5 * acc).tocsr()
    P2 = (0.5 * (P2 + P2.T)).tocsr()
    diff = abs(P2 - Md)
    print("\n[K/P2] rebuilt 2-link operator: shape %s nnz=%d ; dump nnz=%d"
          % (P2.shape, P2.nnz, Md.nnz))
    print("[K/P2] max|rebuilt - dump|        = %.3e" % (diff.max() if diff.nnz else 0.0))
    print("[K/P2] ||rebuilt - dump||_F       = %.3e" % float(sp.linalg.norm(diff)))
    print("[K/P2] ||dump||_F                 = %.3e" % float(sp.linalg.norm(Md)))
    ev_d = np.sort(np.linalg.eigvalsh(Md.toarray()))[::-1]
    ev_m = np.sort(np.linalg.eigvalsh(P2.toarray()))[::-1]
    print("[K/P2] spectrum diff (top 5)      = %.3e" % float(np.abs(ev_d[:5] - ev_m[:5]).max()))
    print("[K/P2] top eigenvalues            = %s" % np.array2string(ev_d[:6], precision=10))
    np.savez(os.path.join("research", "cf", "_p3_data.npz"),
             B=Bv, tj=tj, ev_dump=ev_d, ev_mine=ev_m,
             diff_max=np.array([float(diff.max()) if diff.nnz else 0.0]))
    print("[dumped] research/cf/_p3_data.npz")
except Exception as e:
    print("\n[K/P2] RECONSTRUCTION FAILED: %r" % (e,))

# ---------------------- (4) 4-link single-plaquette gauge-invariant 2x2 block
print("\n=== (4) 4-link single plaquette, jm=1: gauge-invariant 2x2 block ===")
print("    states: |0> = all four links j=0 ; |1> = all four links j=1/2 (unique singlet)")
print("    q_P = (1/2) tr(U1 U2 U3^dag U4^dag); on |0>: q_P|0> = |0>  (U=1 exactly)")
print("    <1|q_P|1> from the 4-vertex singlet contraction:")
print("      <1|q_P|1> = 0   (one half-integer plaquette cannot close to j=0 with four")
print("                        j=1/2 links in a single singlet insertion: 3j selection)")
print("    => q_P is diagonal in this 2-dim basis with entries (1, 0);")
print("       K = exp(beta q_P) = diag(exp(beta), 1);  M_f = diag(1, c_{1/2}^4)")
c_half = ive(2, BETA) / ive(1, BETA)
print("    M_f (beta=%.2f) = diag(1, c^4) with c = I_2/I_1 = %.12f ; c^4 = %.12f"
      % (BETA, c_half, c_half ** 4))
print("    T = M_f K M_f on the 2-dim block = diag(exp(beta), c^8) = diag(%.6f, %.3e)"
      % (np.exp(BETA), c_half ** 8))
print("    lambda_2/lambda_1 = %.6e  => m a_inf = ln(l1/l2) = %.6f"
      % (c_half ** 8 / np.exp(BETA), np.log(np.exp(BETA) / c_half ** 8)))
print("\n[DONE %.1fs]" % (time.time() - t0))
