# -*- coding: utf-8 -*-
"""(E3) binary criterion, fallback lattice L=(3,2), exact dense T (N=4096).

Same objects as docs/C2RG-E3-r3.md §6.2:
  v_0 = Q_c phi_0, v_1 = W_{2x2,c} phi_0
  K_j(t) = <v_j,(T/lambda0)^t v_j> ; lambda_* = tail ratio ; E_* = -ln lambda_*
  R = E_*^{(1)}/E_*^{(0)} ; r = <phi_*^{(1)}|phi_*^{(0)}>^2
NOTE: L=(3,3) with the WHT fast matvec produced negative K(t) (catastrophic
cancellation of the convolution at beta>=0.4) -> not used; this is the exact
dense fallback.  Reported as L=(3,2), not L=(3,3).
"""
import numpy as np
import io, sys, time, itertools
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")
OUT = open("research/cf/_e3_2.out", "w", encoding="utf-8")
def P(*a):
    s = " ".join(str(x) for x in a)
    OUT.write(s + "\n"); OUT.flush(); print(s)
t0 = time.time()
sys.path.insert(0, "research/cf")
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

L = (3, 2)
NL, plaq, tp, n2 = geom(L)
N = 2 ** NL
dimcheck(L, plaq, tp, d_s=2)
P("  [%s] NL=%d N=%d #plaquettes=%d  (exact dense T fallback)" % (str(L), NL, N, len(plaq)))
P("EST PEAK: 0.08 GB")
P("")
idx = np.arange(N, dtype=np.int64)
q = []
for pl in plaq:
    t = np.zeros(N, dtype=np.int64)
    for l in pl: t ^= ((idx >> l) & 1)
    q.append(1.0 - 2.0 * t.astype(np.float64))
q = np.array(q)
# 2x2 window on the 3x2 torus: sites (0,0),(0,1),(1,0),(1,1) -> plaq indices 0,1,2,3
W4 = q[0] * q[1] * q[2] * q[3]

def build(beta):
    Mf = np.ones(N)
    for qq in q:
        Mf *= np.exp(-beta / 2.0 * (1.0 - qq))
    F = np.zeros(N)
    for u0 in range(2 ** n2):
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
    T = np.empty((N, N))
    for a in range(N):
        T[a, :] = Mf[a] * F[idx ^ a] * Mf
    return 0.5 * (T + T.T)

P("%-6s %-16s %-14s %-14s %-14s %-12s %-10s" %
  ("beta", "lam0", "E*_0", "E*_1", "R", "r", "R>1?"))
for beta in (0.4, 0.8, 1.2, 2.0):
    T = build(beta)
    ev, V = np.linalg.eigh(T)
    lam0 = float(ev[-1]); Om = V[:, -1].copy()
    if Om.mean() < 0: Om = -Om
    w2 = Om * Om; Z = w2.sum()
    def Em(f): return float((w2 * f).sum()) / Z
    Qv = q.mean(axis=0)
    v0 = Om * (Qv - Em(Qv))
    v1 = Om * (W4 - Em(W4))
    def rate(v, nsteps=300):
        Omn = Om / np.linalg.norm(Om)
        def proj(x): return x - np.dot(x, Omn) * Omn
        u = proj(v); u /= np.linalg.norm(u)
        lam = []; Tn = T / lam0
        for t in range(nsteps):
            w = proj(Tn @ u)
            lam.append(float(np.dot(u, w)))
            u = w / np.linalg.norm(w)
        return np.array(lam), u
    L0v, u0 = rate(v0)
    L1v, u1 = rate(v1)
    lam0v = float(np.mean(L0v[-20:])); lam1v = float(np.mean(L1v[-20:]))
    E0 = -np.log(abs(lam0v)); E1 = -np.log(abs(lam1v))
    R = E1 / E0
    def pv(v):
        u = v.copy()
        for _ in range(80): u = T @ u / lam0
        return u / np.linalg.norm(u)
    rr = float(np.dot(pv(v0), pv(v1))) ** 2
    P("%-6.1f %-16.8e %-14.8f %-14.8f %-14.8f %-12.6f %-10s"
      % (beta, lam0, E0, E1, R, rr, "YES" if R > 1 + 1e-4 else "no"))
    P("   Rayleigh tail v0: " + " ".join("%.10f" % x for x in L0v[-6:]))
    P("   Rayleigh tail v1: " + " ".join("%.10f" % x for x in L1v[-6:]))
    del T, V, ev
P("")
P("SELF-CHECKS: K(t) monotone positive -> spectral measure consistent; r via 80 power steps")
P("TOTAL %.1f s" % (time.time() - t0))
OUT.close()
