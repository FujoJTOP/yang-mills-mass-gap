# -*- coding: utf-8 -*-
"""(E3) binary criterion, docs/C2RG-E3-r3.md §6.2.

d_s=2, L=(3,3): NL=18, N=2^18, plaq=9, F-kernel.
v_0 = Q_c phi_0,  v_1 = W_{2x2,c} phi_0  (2x2 window = product of 4 plaquette chars, centred).
E_*^{(j)} = -ln lambda_*(v_j) where lambda_* = top atom of the spectral measure of v_j
under T/lambda_0 (extracted from the tail of K_j(t) = <v_j,(T/lambda0)^t v_j>).
R = E_*^{(1)}/E_*^{(0)} ; r = <phi_*^{(1)}|phi_*^{(0)}>^2 (power-iterated projections).
Prediction: R = 1, r > 0.  R > 1 beyond precision would falsify (E3).
"""
import numpy as np
import scipy.sparse.linalg as spla
import io, sys, time, itertools
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")
OUT = open("research/cf/_e3_1.out", "w", encoding="utf-8")
def P(*a):
    s = " ".join(str(x) for x in a)
    OUT.write(s + "\n"); OUT.flush(); print(s)
t0 = time.time()
def guard():
    if time.time() - t0 > 170:
        P("TIME GUARD at %.0fs" % (time.time() - t0)); raise SystemExit(3)

import sys as _s
_s.path.insert(0, "research/cf")
from _dimcheck import dimcheck

def geom(L, d_s=2):
    n2 = int(np.prod(L))
    strides = [1] * d_s
    for i in range(d_s - 2, -1, -1):
        strides[i] = strides[i + 1] * L[i + 1]
    def sid(x): return sum(int(x[i]) * strides[i] for i in range(d_s))
    def lid(x, d): return d * n2 + sid([int(x[i]) % L[i] for i in range(d_s)])
    plaq, tp = [], []
    sites = list(itertools.product(*[range(l) for l in L]))
    for site in sites:
        x = list(site)
        for a in range(d_s):
            for b in range(a + 1, d_s):
                e1 = [0] * d_s; e2 = [0] * d_s; e1[a] = 1; e2[b] = 1
                plaq.append([lid(x, a), lid([x[i] + e1[i] for i in range(d_s)], b),
                             lid(x, b), lid([x[i] + e2[i] for i in range(d_s)], a)])
    for site in sites:
        x = list(site)
        for d in range(d_s):
            e = [0] * d_s; e[d] = 1
            tp.append((sid(x), sid([(x[i] + e[i]) % L[i] for i in range(d_s)]), lid(x, d)))
    return d_s * n2, plaq, tp, n2

def wht(a):
    n = a.size; h = 1
    while h < n:
        v = a.reshape(-1, 2, h)
        t = v[:, 0, :] - v[:, 1, :]
        v[:, 0, :] += v[:, 1, :]; v[:, 1, :] = t
        h *= 2
    return a

L = (3, 3)
NL, plaq, tp, n2 = geom(L)
N = 2 ** NL
dimcheck(L, plaq, tp, d_s=2)
P("  [%s] NL=%d N=%d #plaquettes=%d #time links=%d" % (str(L), NL, N, len(plaq), n2))
P("EST PEAK: 0.15 GB  (vectors of length N, fast matvec)")
P("")

idx = np.arange(N, dtype=np.int64)
q = []
for pl in plaq:
    t = np.zeros(N, dtype=np.int64)
    for l in pl: t ^= ((idx >> l) & 1)
    q.append(1.0 - 2.0 * t.astype(np.float64))
q = np.array(q)
# 2x2 window: plaquettes at (0,0),(1,0),(0,1),(1,1) -> indices 0,1,3,4 in the site ordering
# site ordering: itertools.product(range(3),range(3)) -> (0,0),(0,1),(0,2),(1,0),...
WIN = [0, 1, 3, 4]
W4 = np.ones(N)
for P_ in WIN: W4 *= q[P_]

def build(beta):
    Mf = np.ones(N)
    for qq in q:
        Mf *= np.exp(-beta / 2.0 * (1.0 - qq))
    F = np.zeros(N)
    for u0 in range(2 ** n2):
        guard()
        u0d = [(u0 >> s) & 1 for s in range(n2)]
        d = np.zeros(NL)
        for (s1, s2, ll) in tp:
            d[ll] += 1.0 if u0d[s1] == u0d[s2] else -1.0
        arr = np.ones(1)
        for ll in range(NL):
            nn = arr.size
            aa = np.exp(beta * d[ll]); bb = np.exp(-beta * d[ll])
            new = np.empty(2 * nn); new[:nn] = arr * aa; new[nn:] = arr * bb
            arr = new
        F += arr
    Fh = wht(F.copy())
    def mv(v): return Mf * wht(Fh * wht(Mf * v)) / N
    return Mf, mv

P("%-6s %-16s %-14s %-14s %-14s %-12s %-10s" %
  ("beta", "lam0", "E*_0", "E*_1", "R=E1/E0", "r", "R>1?"))
for beta in (0.4, 0.8, 1.2, 2.0):
    guard()
    Mf, mv = build(beta)
    A = spla.LinearOperator((N, N), matvec=mv, dtype=np.float64)
    val, vec = spla.eigsh(A, k=1, which='LA', ncv=16, tol=1e-11, maxiter=400)
    lam0 = float(val[0]); Om = vec[:, 0].copy()
    if Om.mean() < 0: Om = -Om
    w2 = Om * Om; Z = w2.sum()
    def Em(f): return float((w2 * f).sum()) / Z
    Qv = q.mean(axis=0)
    mQ = Em(Qv); mW = Em(W4)
    v0 = Om * (Qv - mQ)
    v1 = Om * (W4 - mW)
    def rate(v, nsteps=70):
        u = v.copy(); K = []
        for t in range(nsteps):
            K.append(float(np.dot(v, u)) / Z)
            u = mv(u) / lam0
        K = np.array(K)
        # local ratios in the tail
        r = K[1:] / K[:-1]
        lam = float(np.mean(r[-6:]))
        return lam, K, r
    lam0v, K0, r0 = rate(v0)
    lam1v, K1, r1 = rate(v1)
    E0 = -np.log(lam0v); E1 = -np.log(lam1v)
    R = E1 / E0
    # eigenvectors: power-iterate 60 more steps
    def pv(v):
        u = v.copy()
        for _ in range(60): u = mv(u) / lam0
        return u / np.linalg.norm(u)
    p0 = pv(v0); p1 = pv(v1)
    rr = float(np.dot(p0, p1)) ** 2
    P("%-6.1f %-16.8e %-14.8f %-14.8f %-14.8f %-12.6f %-10s"
      % (beta, lam0, E0, E1, R, rr, "YES" if R > 1 + 1e-6 else "no"))
    P("   tail local ratios (v0): " + " ".join("%.10f" % x for x in r0[-6:]))
    P("   tail local ratios (v1): " + " ".join("%.10f" % x for x in r1[-6:]))
P("")
P("SELF-CHECKS")
P("  K(t) uses the same normalisation Z = sum Omega^2 for both vectors")
P("  v_j are orthogonal to the vacuum by construction (E_nu[Q_c]=0, E_nu[W_c]=0)")
P("TOTAL %.1f s" % (time.time() - t0))
OUT.close()
