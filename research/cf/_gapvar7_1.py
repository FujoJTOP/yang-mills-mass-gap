# -*- coding: utf-8 -*-
"""GAP-VAR-7: channel-gap L-trend on the reduced block T|A_C, + chi_zm alignment.

Reduced construction (no full 2^NL space):
  C = <dP> <= (Z_2)^E ;  A_C = span{chi_S : S in C},  |C| = 2^(V-1), V=#plaquettes.
  M_f = prod_P (a + b q_P),  a=e^{-b/2}cosh(b/2), b=e^{-b/2}sinh(b/2)
      => m_U = sum_{S: xor_{P in S} dP = U} a^{V-|S|} b^{|S|}
  K chi_W = Fhat(W) chi_W ,  Fhat(W) = sum_sigma prod_l f(W_l, d_l(sigma)),
      f(0,d)=2cosh(beta d), f(1,d)=-2sinh(beta d)
  M_C[S,T] = sum_{U in C} m_U Fhat(U+T) m_{S+U+T}
Channel gap = max non-vacuum eigenvalue ratio of M_C.

chi_zm alignment (docs/AUDIT-THREEFORM-r1.md §10.1):
  v_k = |O_k|^{-1/2} sum_orbit q_P  =>  chi_zm = K_k(0) = Var_nu(sum_P q_P)/V .
  GAP-VAR-5/6 used Q = sum_P q_P (missing |O|^{1/2}); factor = V.
"""
import numpy as np, io, sys, time, itertools
sys.path.insert(0, "research/cf")
from _dimcheck import dimcheck

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8', errors='replace')
OUT = open("research/cf/_gapvar7_1.out", "w", encoding="utf-8")

def P(*a):
    s = " ".join(str(x) for x in a)
    OUT.write(s + "\n"); OUT.flush(); print(s)

t_start = time.time()
def guard():
    if time.time() - t_start > 180:
        P("TIME GUARD at %.0fs" % (time.time() - t_start)); raise SystemExit(3)

def geom(L, d_s=2):
    n2 = int(np.prod(L))
    strides = [1] * d_s
    for i in range(d_s - 2, -1, -1):
        strides[i] = strides[i + 1] * L[i + 1]
    def sid(x): return sum(int(x[i]) * strides[i] for i in range(d_s))
    def lid(x, d):
        return d * n2 + sid([int(x[i]) % L[i] for i in range(d_s)])
    plaq, tp = [], []
    sites = list(itertools.product(*[range(l) for l in L]))
    for site in sites:
        x = list(site)
        for a in range(d_s):
            for b in range(a + 1, d_s):
                e1 = [0] * d_s; e2 = [0] * d_s
                e1[a] = 1; e2[b] = 1
                plaq.append([lid(x, a),
                             lid([x[i] + e1[i] for i in range(d_s)], b),
                             lid(x, b),
                             lid([x[i] + e2[i] for i in range(d_s)], a)])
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

def reduced_mu(L, beta):
    NL, plaq, tp, n2 = geom(L)
    V = len(plaq); d = 2 ** (V - 1)
    bounds = []
    for pl in plaq:
        b = 0
        for l in pl: b ^= (1 << l)
        bounds.append(b)
    Cset = gf2_span(bounds)
    assert len(Cset) == d, "|C| != 2^(V-1): %d vs %d" % (len(Cset), d)
    pos = {A: i for i, A in enumerate(Cset)}
    # m_U
    aa = np.exp(-beta / 2) * np.cosh(beta / 2)
    bb = np.exp(-beta / 2) * np.sinh(beta / 2)
    mv = np.zeros(d)
    for S in range(1 << V):
        U = 0; k = 0
        for Pi in range(V):
            if (S >> Pi) & 1:
                U ^= bounds[Pi]; k += 1
        mv[pos[U]] += aa ** (V - k) * bb ** k
    # Fhat on C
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
        vals = np.where(bits == 0, c0[None, :], c1[None, :])
        Fh += vals.prod(axis=1)
    # M_C
    Q = np.array([[pos[a ^ b] for b in Cset] for a in Cset], dtype=np.int64)
    FK = Fh[Q]; MKv = mv[Q]
    inner = MKv[:, Q]
    M = np.einsum('k,kj,ikj->ij', mv, FK, inner)
    M = 0.5 * (M + M.T)
    ev = np.linalg.eigvalsh(M)
    ev = np.sort(ev)[::-1]
    r = ev / ev[0]
    return r, V, d, NL, n2

P("=" * 78)
P("PART 1  reduced block T|A_C : channel gap = max non-vacuum lambda")
P("%-8s %-4s %-5s %-5s %-8s %-16s %-16s %-10s" %
  ("L", "V", "|C|", "N", "beta", "mu (channel max)", "1-mu", "t_Q=-ln mu"))
TAU = {}
for L in [(2, 2), (3, 2), (4, 2), (3, 3)]:
    NL, plaq, tp, n2 = geom(L)
    dimcheck(L, plaq, tp, d_s=2)
    V = len(plaq)
    peak = 3 * (2 ** (V - 1)) ** 3 * 8 + 4 * 2 ** NL * 0 + 64 * (2 ** (V - 1)) ** 2 * 8
    P("  [%s] |X|(full)=2^%d ; reduced dim |C|=2^%d ; EST PEAK(reduced)=%.3f GB"
      % (str(L), NL, V - 1, peak / 1e9))
    assert peak < 3e9
    for beta in (0.5, 1.0):
        guard()
        r, V, d, NL, n2 = reduced_mu(L, beta)
        mu = float(r[1]); tq = -np.log(mu)
        TAU[(str(L), beta)] = (mu, tq)
        P("%-8s %-4d %-5d %-5d %-8.2f %-16.10f %-16.10f %-10.6f"
          % (str(L), V, d, 2 ** NL, beta, mu, 1 - mu, tq))
        P("        top-5 r = " + " ".join("%.10f" % x for x in r[:5]))
P("")

# self-check against GAP-VAR-6 full-space values
P("SELF-CHECK vs GAP-VAR-6 full dense (B, C):")
exp = {("(2, 2)", 0.5): 0.0788762793, ("(2, 2)", 1.0): 0.0324132312,
       ("(3, 2)", 0.5): 0.0990124430, ("(3, 2)", 1.0): 0.0417831212}
for k, v in exp.items():
    got = TAU[k][0]
    P("   %s beta=%.1f : reduced=%.10f  full=%.10f  |diff|=%.2e"
      % (k[0], k[1], got, v, abs(got - v)))
P("")

# trend fits  1-mu = c0 + c1/V   and  1-mu = c0 + c1/sqrt(V)
P("TREND fits of y=1-mu:")
for beta in (0.5, 1.0):
    Vs = []; ys = []
    for L in [(2, 2), (3, 2), (4, 2), (3, 3)]:
        mu, _ = TAU[(str(L), beta)]
        Vs.append(len(geom(L)[1])); ys.append(1 - mu)
    Vs = np.array(Vs, float); ys = np.array(ys)
    for name, x in (("1/V", 1.0 / Vs), ("1/sqrt(V)", 1.0 / np.sqrt(Vs))):
        A = np.vstack([np.ones_like(x), x]).T
        coef, res, *_ = np.linalg.lstsq(A, ys, rcond=None)
        pred = A @ coef
        P("   beta=%.1f  y = %.6f + %.6f*(%s)   max|res|=%.2e"
          % (beta, coef[0], coef[1], name, np.max(np.abs(pred - ys))))
    P("   beta=%.1f  data: V=%s  y=%s" % (beta, list(Vs.astype(int)),
                                          ["%.6f" % y for y in ys]))
P("")

# ---------------------------------------------------------- PART 2: chi_zm
P("=" * 78)
P("PART 2  chi_zm normalisation (docs/AUDIT-THREEFORM-r1.md §10.1)")
P("  GAP-VAR-5/6 used Q = sum_P q_P ;  correct vector v_k = |O|^{-1/2} sum q_P")
P("  => K_k(0) = Var_nu(sum_P q_P) / V ,  i.e. x = K_old(0)/V , weights w/V")
def full_chi(L, beta):
    NL, plaq, tp, n2 = geom(L)
    N = 2 ** NL
    idx = np.arange(N, dtype=np.int64)
    qlist = []
    for pl in plaq:
        t = np.zeros(N, dtype=np.int64)
        for l in pl: t ^= ((idx >> l) & 1)
        qlist.append(1.0 - 2.0 * t.astype(np.float64))
    qlist = np.array(qlist)
    Mf = np.ones(N)
    for q in qlist: Mf *= np.exp(-beta / 2.0 * (1.0 - q))
    F = np.zeros(N)
    for u0 in range(2 ** n2):
        u0d = [(u0 >> s) & 1 for s in range(n2)]
        d = np.zeros(NL)
        for (s1, s2, ll) in tp:
            d[ll] += 1.0 if u0d[s1] == u0d[s2] else -1.0
        arr = np.ones(1)
        for ll in range(NL):
            nn = arr.size
            aa = np.exp(beta * d[ll]); bbb = np.exp(-beta * d[ll])
            new = np.empty(2 * nn); new[:nn] = arr * aa; new[nn:] = arr * bbb
            arr = new
        F += arr
    T = np.empty((N, N))
    for a in range(N): T[a, :] = Mf[a] * F[idx ^ a] * Mf
    ev, Vm = np.linalg.eigh(0.5 * (T + T.T))
    o = np.argsort(ev)[::-1]; ev = ev[o]; Vm = Vm[:, o]
    Om = Vm[:, 0].copy()
    if Om.mean() < 0: Om = -Om
    w2 = Om * Om; Z = w2.sum()
    Qs = qlist.sum(axis=0)
    mQ = float((w2 * Qs).sum()) / Z
    h = Om * (Qs - mQ)
    K0 = float(np.dot(h, h)) / Z
    # weights via eigenvectors
    c = Vm.T @ h; w = (c * c) / Z
    return K0, w, float(ev[0])

P("%-8s %-5s %-8s %-16s %-16s %-12s" % ("L", "V", "beta", "K_old(0)", "chi_zm=K/V", "ratio"))
for L in [(2, 2), (3, 2)]:
    for beta in (0.5, 1.0):
        guard()
        K0, w, l0 = full_chi(L, beta)
        V = len(geom(L)[1])
        P("%-8s %-5d %-8.2f %-16.10e %-16.10e %-12.2f"
          % (str(L), V, beta, K0, K0 / V, V))
        if L == (2, 2) and beta == 1.0:
            idx = np.argsort(w)[::-1][:4]
            P("        top weights (old) = " + " ".join("%.6e" % w[i] for i in idx))
            P("        top weights (new) = " + " ".join("%.6e" % (w[i] / V) for i in idx))
            P("        sum(old)=%.10e  sum(new)=%.10e" % (w.sum(), w.sum() / V))
P("")
P("TOTAL elapsed %.1f s" % (time.time() - t_start))
OUT.close()
