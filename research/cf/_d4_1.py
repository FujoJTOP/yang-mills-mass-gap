# -*- coding: utf-8 -*-
"""(D4) kill test, executable part: mu_Q(beta) on the 3D Z2 testbed.

mu_Q(beta,L) = max non-vacuum eigenvalue ratio of the reduced channel block T|A_C.
beta in [0,6], L = (2,2),(3,2),(4,2).
(D4) would claim: mu_Q(beta,L) <= max{ mu_Q(0,L), lim_{beta->inf} mu_Q }.
At beta=0 the Wilson transfer matrix is T = M_f K M_f with M_f=1 and
K(u,u') = F(u xor u'), F = const  =>  T = c*J is RANK ONE  =>  mu_Q(0,L) = 0.
"""
import numpy as np
import io, sys, time, itertools
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8', errors='replace')
OUT = open("research/cf/_d4_1.out", "w", encoding="utf-8")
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
    for v in vecs: span = span | {s ^ v for s in span}
    return sorted(span)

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
            if (S >> Pi) & 1: U ^= bounds[Pi]; k += 1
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
    M = np.einsum('k,kj,ikj->ij', mv, FK, MK[:, Q])
    M = 0.5 * (M + M.T)
    ev = np.sort(np.linalg.eigvalsh(M))[::-1]
    return float(ev[1] / ev[0]), float(ev[0])

P("GATE: d_s=2 (3D spacetime), reduced channel block T|A_C, L=(2,2),(3,2),(4,2)")
P("  mu_Q = max non-vacuum lambda ratio")
P("EST PEAK: 0.05 GB")
P("")
betas = [0.0, 0.05, 0.1, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0]
res = {}
for L in [(2, 2), (3, 2), (4, 2)]:
    for beta in betas:
        mu, top = reduced_mu(L, beta)
        res[(L, beta)] = mu
P("%-8s %s" % ("L", " ".join("%9.3f" % b for b in betas)))
for L in [(2, 2), (3, 2), (4, 2)]:
    P("%-8s %s" % (str(L), " ".join("%9.3e" % res[(L, b)] for b in betas)))
P("")
P("endpoints / maxima:")
for L in [(2, 2), (3, 2), (4, 2)]:
    mus = [res[(L, b)] for b in betas]
    imax = int(np.argmax(mus))
    P("  L=%s : mu_Q(0)=%.3e ; mu_Q(6)=%.3e ; max=%.6f at beta*=%.3f ; bump ratio max/max(ends)=%.3e"
      % (str(L), mus[0], mus[-1], mus[imax], betas[imax], mus[imax] / max(mus[0], mus[-1], 1e-300)))
P("")
P("SELF-CHECK: at beta=0 the reduced block should be rank one (only the vacuum)")
for L in [(2, 2), (3, 2), (4, 2)]:
    mu, top = reduced_mu(L, 0.0)
    P("  L=%s : mu_Q(0)=%.3e (expect 0), top eigenvalue=%.6e" % (str(L), mu, top))
P("TOTAL %.1f s" % (time.time() - t0))
OUT.close()
