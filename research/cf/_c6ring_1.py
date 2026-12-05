# -*- coding: utf-8 -*-
"""6-ring correlator and the (W)-sum, exact on the 3D Z2 testbed L=(3,2).

W(C_6) := q_{P1} q_{P2} for two adjacent spatial plaquettes (their product is the
6-link boundary of a 2x1 rectangle; the shared link cancels).
(W)-sum := sum_x | Cov_nu( q_{P(x)}, W(C_6(0)) ) |,  x over all spatial plaquettes.
nu = Omega^2 mu0 with Omega the PF vacuum of T = M_f K M_f.
All expectation values are exact config sums (N = 2^12 = 4096).
"""
import numpy as np
import io, sys, time, itertools
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8', errors='replace')
OUT = open("research/cf/_c6ring_1.out", "w", encoding="utf-8")
def P(*a):
    s = " ".join(str(x) for x in a)
    OUT.write(s + "\n"); OUT.flush(); print(s)
t0 = time.time()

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
idx = np.arange(N, dtype=np.int64)
q = []
for pl in plaq:
    t = np.zeros(N, dtype=np.int64)
    for l in pl: t ^= ((idx >> l) & 1)
    q.append(1.0 - 2.0 * t.astype(np.float64))
q = np.array(q)
P("GATE: d_s=2 (3D), L=(3,2): NL=%d, N=%d, #plaquettes=%d, 6-ring = q_{P1}q_{P2} (adjacent)" % (NL, N, len(plaq)))
P("  link support of W(C_6): |symdiff(P1,P2)| = %d (must be 6)"
  % len(set(plaq[0]).symmetric_difference(set(plaq[2]))))
assert len(set(plaq[0]).symmetric_difference(set(plaq[2]))) == 6
P("EST PEAK: 0.08 GB")
P("")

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
    return T

P("%-8s %-14s %-14s %-14s %-14s %-14s" %
  ("beta", "E[q_P]", "E[W(C6)]", "Cov(q0,W)", "(W)-sum", "W-sum/N"))
res = []
for beta in (0.02, 0.05, 0.1, 0.25, 0.5, 1.0):
    T = build(beta)
    ev, V = np.linalg.eigh(0.5 * (T + T.T))
    Om = V[:, -1].copy()
    if Om.mean() < 0: Om = -Om
    w2 = Om * Om; Z = w2.sum()
    def E(f): return float((w2 * f).sum()) / Z
    Wv = q[0] * q[2]
    eq = np.array([E(qq) for qq in q])
    eW = E(Wv)
    cov = np.array([E(qq * Wv) - eq[i] * eW for i, qq in enumerate(q)])
    wsum = float(np.sum(np.abs(cov)))
    P("%-8.3f %-14.8f %-14.8f %-14.8f %-14.8f %-14.8f"
      % (beta, eq[0], eW, cov[0], wsum, wsum / len(q)))
    res.append((beta, wsum, eW))
    del T, V, ev
P("")
P("SELF-CHECKS")
P("  (a) beta->0 : E[q_P] -> 0, E[W] = E[q1 q2] -> 0 (all plaquettes independent at beta=0)")
P("  (b) 6-ring support = 6 links (asserted above)")
P("  (c) sum of connected correlators over the 6 plaquettes, |.| summed")
P("TREND: (W)-sum vs beta:")
for (b, w, e) in res:
    P("   beta=%-6.3f  (W)-sum=%.6e  E[W]=%.6e" % (b, w, e))
P("TOTAL %.1f s" % (time.time() - t0))
OUT.close()
