"""Birkhoff projective diameter of the plaquette-channel induced kernel.

Model: the P3 single-plaquette sub-model (4 links, jm=1).
  invariant subspace: dim 2, q_P = (1/2) sigma_x,  K = exp(beta q_P),
  M_f = diag(1, c^4) with c = I_2(beta)/I_1(beta),  T = M_f K M_f.
  T = [[ ch,        c4 sh    ],
       [ c4 sh,     c8 ch    ]],   ch = cosh(beta/2), sh = sinh(beta/2).

Birkhoff projective diameter of a positive kernel p (reference measure = counting):
  Delta = sup_{x,x',y,y'} log[ p(x,y) p(x',y') / ( p(x,y') p(x',y) ) ].
For a 2x2 positive matrix this is exactly |log(T00 T11/T01^2)| ; more generally
  Delta = 2 * max_{i,k,j} | log( p_ij / p_kj ) |     (rows i,k of one column j).

Outputs: closed form, numerical table for beta in {0.3, 0.8, 1.5, 2.5, 4.0},
the induced kappa = tanh(Delta/4), and the strict-positivity check on the full
625-dimensional truncated transfer operator (zeros => Delta = infinity => the
Birkhoff mechanism is NOT applicable in the strict sense).
"""
import numpy as np, scipy.sparse as sp, functools, json
from scipy.special import ive
from sympy.physics.wigner import wigner_3j
from sympy import Rational, N as sN

print("=== SUB-MODEL GATE (single plaquette, 4 links; NOT a 3D spatial lattice) ===")
print("[S-1] links=4  [S-2] plaquettes=1  [S-3] d(jm=1)=5  [S-4] 5^4=625, inv dim=2")
EST = 0.30e9
print("EST PEAK: %.2f GB" % (EST / 1e9))
assert EST < 3e9

Bv = np.frombuffer(open("research/unconditional/w7/_data_jm1/B.i32", "rb").read(), dtype=np.int32)
B = [(int(Bv[3 * i]), int(Bv[3 * i + 1]), int(Bv[3 * i + 2])) for i in range(len(Bv) // 3)]
dl = len(B); index = {b: i for i, b in enumerate(B)}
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

# per-link heat-kernel weight (diagonal in j): state 0 -> 1, j=1/2 -> c
def mf_vec(beta):
    c = ive(2, beta) / ive(1, beta)
    return np.array([1.0 if B[i][0] == 0 else c for i in range(dl)])

BETAS = [0.3, 0.8, 1.5, 2.5, 4.0]
rows = []
print("\n=== (a) 2x2 induced kernel: closed form Delta_pl = 2*|log coth(beta/2)| ===")
print("%-6s %10s %10s %12s %12s %10s" % ("beta", "c=I2/I1", "T00", "T11", "T01", "Delta_pl"))
for beta in BETAS:
    c = ive(2, beta) / ive(1, beta)
    ch, sh = np.cosh(beta / 2), np.sinh(beta / 2)
    c4, c8 = c ** 4, c ** 8
    T = np.array([[ch, c4 * sh], [c4 * sh, c8 * ch]])
    # exact 2x2 diameter = |log(T00*T11/(T01*T10))|
    delta = abs(np.log(T[0, 0] * T[1, 1] / (T[0, 1] * T[1, 0])))
    delta_cf = 2 * abs(np.log(1.0 / np.tanh(beta / 2)))
    kappa = np.tanh(delta / 4)
    print("%-6.2f %10.6f %10.6f %12.8f %12.8f %10.6f   (closed form %.6f, kappa=%.6f)"
          % (beta, c, T[0, 0], T[1, 1], T[0, 1], delta, delta_cf, kappa))
    rows.append(dict(beta=beta, c=c, T00=T[0, 0], T11=T[1, 1], T01=T[0, 1],
                     Delta_pl=float(delta), Delta_pl_closed=float(delta_cf),
                     kappa=float(kappa)))

print("\n=== (b) strict positivity on the 625-dim truncated transfer operator ===")
print("    T625 = M_f exp(beta q_P) M_f ; Delta finite requires ALL entries > 0")
for beta in (0.3, 2.5, 4.0):
    m1 = mf_vec(beta)
    mf = np.kron(np.kron(np.kron(m1, m1), m1), m1)
    Q = qP.toarray()
    K = np.real(np.array([[0.0]]))
    # dense 625x625 matrix exponential via eigendecomposition (q_P is symmetric)
    w, V = np.linalg.eigh(Q)
    K = (V * np.exp(beta * w)) @ V.T
    T = (mf[:, None] * K) * mf[None, :]
    nz = int(np.sum(np.abs(T) > 1e-14))
    mn = float(np.min(T)); mx = float(np.max(T))
    L = np.log(np.where(np.abs(T) > 1e-14, T, 1.0))
    mask = np.abs(T) > 1e-14
    # Delta = 2 max_{i,k,j} |log(T_ij/T_kj)| over same-column pairs with both nonzero
    Del = 0.0
    for j in range(T.shape[0]):
        col = T[:, j]
        good = col > 1e-14
        if good.sum() < 2:
            continue
        vals = np.log(col[good])
        Del = max(Del, 2.0 * (vals.max() - vals.min()))
    print("  beta=%.2f : nonzero entries %d/%d (%.2f%%) ; min=%.3e max=%.3e ; Delta_625 = %.4f%s"
          % (beta, nz, T.size, 100.0 * nz / T.size, mn, mx, Del,
             "  <-- ZEROS PRESENT => Delta=infinity (not strictly positive)" if nz < T.size else ""))

print("\n=== (c) reading (numbers only) ===")
print("  Delta_pl = 2|log coth(beta/2)| :  beta->0  gives ~2log(2/beta) (grows like log(1/beta)),")
print("                                    beta->inf gives ~4 e^{-beta} (decays exponentially to 0).")
print("  No L dependence: the sub-model has no spatial extent.")
print("  kappa = tanh(Delta/4) below 1 for every finite beta => contraction present locally.")

with open("research/cf/_newmech_birkhoff_delta.json", "w") as fh:
    json.dump(rows, fh, indent=1)
print("\n[written] research/cf/_newmech_birkhoff_delta.json")
