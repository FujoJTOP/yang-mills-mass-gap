# -*- coding: utf-8 -*-
"""(JC) sign test: Cov(eta_P, eta_Q) for adjacent plaquettes sharing one link.

3D Z2 testbed, L=(3,2), NL=12, N=4096, 6 plaquettes; physical slice measure
nu = Omega^2 mu0 (Omega = PF vacuum of T = M_f K M_f).
eta_P = 1[q_P < 0].

Conditioning on every link except the shared link u: q_P = c_P u, q_Q = c_Q u,
hence  Cov(eta_P, eta_Q | background) = c_P c_Q * p(1-p),  p = P(u=+1 | bg).
=> sign is decided by c_P c_Q; the aligned background has c_P = c_Q.
Tower check: sum_bg P(bg) Cov_cond(bg) == Cov_full.
"""
import numpy as np
import io, sys, time, itertools
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8', errors='replace')
OUT = open("research/cf/_jc_1.out", "w", encoding="utf-8")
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
shared = sorted(set(plaq[0]) & set(plaq[2]))
P("GATE: d_s=2 (3D), L=(3,2): NL=%d, N=%d, 6 plaquettes; pair (P0,P2) shares %d link(s) %s"
  % (NL, N, len(shared), shared))
assert len(shared) == 1
l0 = shared[0]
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

rng = np.random.default_rng(5)
P("%-8s %-14s %-14s %-14s %-14s %-12s" %
  ("beta", "P(eta_P)", "P(eta_Q)", "P(both)", "Cov_full", "sign"))
rows = []
for beta in (1.0 / 9, 1.0, 2.0):
    T = build(beta)
    ev, V = np.linalg.eigh(0.5 * (T + T.T))
    Om = V[:, -1].copy()
    if Om.mean() < 0: Om = -Om
    w = Om * Om; w /= w.sum()
    eP = float((w * (q[0] < 0)).sum()); eQ = float((w * (q[2] < 0)).sum())
    ePQ = float((w * (q[0] < 0) * (q[2] < 0)).sum())
    cov = ePQ - eP * eQ
    P("%-8.4f %-14.8f %-14.8f %-14.8f %-14.8e %-12s" % (beta, eP, eQ, ePQ, cov, "+" if cov > 0 else "-"))
    # conditional decomposition over the 2048 backgrounds (bit l0 = 0)
    mask = ((idx >> l0) & 1) == 0
    a = idx[mask]
    b = a ^ (1 << l0)
    wa = w[a]; wb = w[b]
    p = wa / (wa + wb)
    cS = q[0][a] * q[2][a]          # c_P * c_Q  (u=+1 on these configs)
    covc = cS * p * (1.0 - p)
    wbg = wa + wb
    cov_tower = float((wbg * covc).sum())
    neg = float(wbg[cS < 0].sum())
    pos = float(wbg[cS > 0].sum())
    zero = float(wbg[cS == 0].sum())
    # aligned background = all other links +1 = config 0 (bit l0 = 0)
    # conditional at the aligned background (all other links +1): config a0 = 0 (all +1)
    p_al = float(w[0] / (w[0] + w[1 << l0])) if True else np.nan
    cS_al = float(q[0][0] * q[2][0])
    cov_al = cS_al * p_al * (1.0 - p_al)
    # 20 random backgrounds
    pick = rng.choice(len(a), size=20, replace=False)
    vals = covc[pick]
    P("   cond: tower residual |sum wbg cov - cov_full| = %.2e" % abs(cov_tower - cov))
    P("   background sign split: P(c_P c_Q=+1)=%.6f  P(-1)=%.6f  P(0)=%.6f"
      % (pos, neg, zero))
    P("   aligned bg (all other links +1): p=%.8f c_Pc_Q=%+.0f cov=%+.8e" % (p_al, cS_al, cov_al))
    P("   20 random bgs: cov in [%.3e, %.3e]; #negative=%d/20"
      % (vals.min(), vals.max(), int((vals < 0).sum())))
    P("   cond cov range over all bgs: [%.3e, %.3e]"
      % (covc.min(), covc.max()))
    rows.append((beta, cov, neg, pos, p_al, cov_al))
    del T, V, ev
P("")
P("SELF-CHECKS")
P("  (a) tower identity sum_bg P(bg) Cov_cond = Cov_full (residual printed per beta)")
P("  (b) conditional Cov = c_P c_Q p(1-p) is exact (one free link)")
P("  (c) |B|=3 abstract counterexample (GAP-VAR-19): marginals 1/2, pairwise 0.24,")
P("      triple 0.20 -> check consistency: 0.2+3*0.04+3*0.22+P000=1 => P000=0.02")
tab = {"111": 0.20}
for k in ("110", "101", "011"): tab[k] = 0.04
for k in ("100", "010", "001"): tab[k] = 0.22
tab["000"] = 0.02
P("      sum = %.6f ; P(1)=%.6f ; P(pair 11)=%.6f ; P(111)=%.6f"
  % (sum(tab.values()), tab["111"] + tab["110"] + tab["101"] + tab["100"],
     tab["111"] + tab["110"], tab["111"]))
P("      pairwise Cov = %.6f (<0) ; triple/marginal^3 = %.6f (>1)"
  % (tab["111"] + tab["110"] - 0.25, tab["111"] / 0.125))
P("TOTAL %.1f s" % (time.time() - t0))
OUT.close()
