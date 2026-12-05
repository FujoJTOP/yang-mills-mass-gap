# -*- coding: utf-8 -*-
"""Mid-window probe: channel mu_Q and Dobrushin-type eta_L on the 3D Z2 testbed.

T = M_f K M_f, K(u,u') = F(u xor u'), F>0 (lattice temporal staples).
mu_Q = max non-vacuum eigenvalue ratio of the reduced block T|A_C (channel gap).
eta_L = 1 - inf F / sup F   (kernel-ratio / Dobrushin contraction proxy).
L = (2,2),(3,2),(4,2) ; beta = 1/9, 0.5, 1, 2.
"""
import numpy as np
import io, sys, time, itertools
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8', errors='replace')
OUT = open("research/cf/_midwin_1.out", "w", encoding="utf-8")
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

def gf2_span(vecs):
    span = {0}
    for v in vecs:
        span = span | {s ^ v for s in span}
    return sorted(span)

def build_F(L, beta):
    NL, plaq, tp, n2 = geom(L)
    N = 2 ** NL
    F = np.zeros(N)
    for u0 in range(2 ** n2):
        u0d = [(u0 >> s) & 1 for s in range(n2)]
        d = np.zeros(NL)
        for (s1, s2, ll) in tp:
            d[ll] += 1.0 if u0d[s1] == u0d[s2] else -1.0
        arr = np.ones(1)
        for ll in range(NL):
            nn = arr.size
            a = np.exp(beta * d[ll]); b = np.exp(-beta * d[ll])
            new = np.empty(2 * nn); new[:nn] = arr * a; new[nn:] = arr * b
            arr = new
        F += arr
    return F

def reduced_mu(L, beta):
    NL, plaq, tp, n2 = geom(L)
    V = len(plaq); d = 2 ** (V - 1)
    bounds = []
    for pl in plaq:
        b = 0
        for l in pl: b ^= (1 << l)
        bounds.append(b)
    Cset = gf2_span(bounds)
    assert len(Cset) == d
    pos = {A: i for i, A in enumerate(Cset)}
    aa = np.exp(-beta / 2) * np.cosh(beta / 2)
    bb = np.exp(-beta / 2) * np.sinh(beta / 2)
    mv = np.zeros(d)
    for S in range(1 << V):
        U = 0; k = 0
        for Pi in range(V):
            if (S >> Pi) & 1:
                U ^= bounds[Pi]; k += 1
        mv[pos[U]] += aa ** (V - k) * bb ** k
    bits = np.zeros((d, NL), dtype=np.int8)
    for i, W in enumerate(Cset):
        for l in range(NL): bits[i, l] = (W >> l) & 1
    Fh = np.zeros(d)
    for u0 in range(1 << n2):
        u0d = [(u0 >> s) & 1 for s in range(n2)]
        dd = np.zeros(NL)
        for (s1, s2, ll) in tp:
            dd[ll] += 1.0 if u0d[s1] == u0d[s2] else -1.0
        c0 = 2.0 * np.cosh(beta * dd); c1 = -2.0 * np.sinh(beta * dd)
        Fh += np.where(bits == 0, c0[None, :], c1[None, :]).prod(axis=1)
    Q = np.array([[pos[a ^ b] for b in Cset] for a in Cset], dtype=np.int64)
    FK = Fh[Q]; MK = mv[Q]
    inner = MK[:, Q]
    M = np.einsum('k,kj,ikj->ij', mv, FK, inner)
    M = 0.5 * (M + M.T)
    ev = np.sort(np.linalg.eigvalsh(M))[::-1]
    return float(ev[1] / ev[0]), d

P("GATE: d_s=2 spatial (3D spacetime), L=(2,2),(3,2),(4,2); reduced channel block T|A_C")
P("  mu_Q = max non-vacuum lambda ratio ; eta_L = 1 - inf F/sup F (Dobrushin ratio proxy)")
P("EST PEAK: 0.05 GB")
P("")
P("%-8s %-6s %-6s %-16s %-16s %-16s %-8s" %
  ("L", "V", "|C|", "beta", "mu_Q", "infF/supF", "eta_L"))
res = {}
for L in [(2, 2), (3, 2), (4, 2)]:
    NL, plaq, tp, n2 = geom(L)
    V = len(plaq)
    for beta in (1.0 / 9, 0.5, 1.0, 2.0):
        F = build_F(L, beta)
        fmin, fmax = float(F.min()), float(F.max())
        ratio = fmin / fmax
        eta = 1.0 - ratio
        mu, d = reduced_mu(L, beta)
        res[(L, beta)] = (mu, ratio, eta)
        P("%-8s %-6d %-6d %-16.6f %-16.10f %-16.8e %-8.5f"
          % (str(L), V, d, beta, mu, ratio, eta))
P("")

P("TREND across L at fixed beta:")
for beta in (1.0 / 9, 0.5, 1.0, 2.0):
    mus = [res[((L, ), beta)][0] if False else res[(L, beta)][0] for L in [(2, 2), (3, 2), (4, 2)]]
    P("   beta=%-8.4f mu_Q : %s  (min %.6f, max %.6f)"
      % (beta, " ".join("%.8f" % x for x in mus), min(mus), max(mus)))
P("")
P("SELF-CHECK: reduced construction vs GAP-VAR-7 full dense (L=(2,2),(3,2), beta=0.5,1)")
ref = {((2, 2), 0.5): 0.0788762793, ((2, 2), 1.0): 0.0324132312,
       ((3, 2), 0.5): 0.0990124430, ((3, 2), 1.0): 0.0417831212}
for k, v in ref.items():
    got = res[k][0]
    P("   %s beta=%.1f : %.10f vs %.10f  |d|=%.2e" % (str(k[0]), k[1], got, v, abs(got - v)))
P("TOTAL %.1f s" % (time.time() - t0))
OUT.close()
