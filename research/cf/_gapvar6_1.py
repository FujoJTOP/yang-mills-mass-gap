# -*- coding: utf-8 -*-
"""GAP-VAR-6: channel / slow-mode decoupling probe.

Model: d_s=2 spatial dims (spacetime 3D), T = M_f K M_f,
  K(u,u') = F(u xor u'),  F > 0,   M_f = exp(-(beta/2) sum_P (1-q_P)).

EXACT structural splitting used for the "exact zero" claim:
  let C = <dP : P spatial plaquette>  <=  (Z_2)^E   (GF(2) span of boundaries),
      A_C = span{ chi_S : S in C }   (characters chi_S(u)=(-1)^{sum_{l in S} u_l}).
  K is diagonal in the character basis; M_f = c prod_P(1+t q_P) has character
  support inside C.  Hence T A_C subset A_C and T A_C^perp subset A_C^perp
  EXACTLY (integer/combinatorial, not floating point).  Q_c in A_C.
  => any eigenvector in A_C^perp has <Q_c,v> = 0 identically.

Outputs: top spectrum of T, block membership of each level (C / complement),
character support of the top modes, and the slowest mode visible to Q_c.
"""
import numpy as np, io, sys, time, itertools
sys.path.insert(0, "research/cf")
from _dimcheck import dimcheck

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8', errors='replace')
OUT = open("research/cf/_gapvar6_1.out", "w", encoding="utf-8")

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

def wht(a):
    a = a.copy(); n = a.size; h = 1
    while h < n:
        v = a.reshape(-1, 2, h)
        t = v[:, 0, :] - v[:, 1, :]
        v[:, 0, :] += v[:, 1, :]; v[:, 1, :] = t
        h *= 2
    return a

def gf2_span(vecs):
    span = {0}
    for v in vecs:
        span = span | {s ^ v for s in span}
    return sorted(span)

def run(L, betas, tag):
    NL, plaq, tp, n2 = geom(L)
    N = 2 ** NL
    dimcheck(L, plaq, tp, d_s=2)
    P("[%s] |X|=2^%d=%d  #spatial links=%d  #time links=%d  #plaquettes=%d"
      % (tag, NL, N, NL, n2, len(plaq)))
    peak = 7 * N * N * 8 + 64 * N * 8
    P("EST PEAK(%s): %.3f GB" % (tag, peak / 1e9))
    assert peak < 3e9, "PEAK TOO LARGE"
    idx = np.arange(N, dtype=np.int64)
    par = np.array([bin(a).count("1") & 1 for a in range(N)], dtype=np.int64)
    qlist = []
    for pl in plaq:
        t = np.zeros(N, dtype=np.int64)
        for l in pl: t ^= ((idx >> l) & 1)
        qlist.append(1.0 - 2.0 * t.astype(np.float64))
    qlist = np.array(qlist)
    bounds = []
    for pl in plaq:
        b = 0
        for l in pl: b ^= (1 << l)
        bounds.append(b)
    Cset = gf2_span(bounds)
    rank = int(round(np.log2(len(Cset))))
    SQ = sorted(set([0] + bounds))
    P("[%s] GF(2) plaquette-boundary span: |C|=2^%d=%d ;  S_Q={0}+plaquettes : %d chars ; S_Q subset C : %s"
      % (tag, rank, len(Cset), len(SQ), set(SQ) <= set(Cset)))

    def build(beta):
        Mf = np.ones(N, dtype=np.float64)
        for q in qlist: Mf *= np.exp(-beta / 2.0 * (1.0 - q))
        F = np.zeros(N, dtype=np.float64)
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
        T = np.empty((N, N), dtype=np.float64)
        for a in range(N):
            T[a, :] = Mf[a] * F[idx ^ a] * Mf
        return Mf, T

    for beta in betas:
        guard()
        Mf, T = build(beta)
        ev, V = np.linalg.eigh(0.5 * (T + T.T))
        o = np.argsort(ev)[::-1]; ev = ev[o]; V = V[:, o]
        lam0 = float(ev[0]); r = ev / lam0
        P("")
        P("--- %s  beta=%.2f ---" % (tag, beta))
        P("   top-8 r_n = " + " ".join("%.10f" % x for x in r[:8]))
        # exact C-block: M_C[i,j] = (1/N) chi_i . T chi_j
        d = len(Cset)
        chis = np.empty((d, N), dtype=np.float64)
        for i, S in enumerate(Cset):
            chis[i] = 1.0 - 2.0 * (par[np.bitwise_and(idx, S)])
        Tchi = chis @ T.T          # rows: T chi_j
        MC = (chis @ Tchi.T) / N
        MC = 0.5 * (MC + MC.T)
        evc = np.linalg.eigvalsh(MC)
        evc = np.sort(evc)[::-1]
        P("   spec(T|A_C) [%d levels] : %s" % (d, " ".join("%.10f" % (x / lam0) for x in evc[:min(8, d)])))
        # membership of the top-8 full levels
        mem = []
        for i in range(8):
            dmin = float(np.min(np.abs(evc - ev[i])))
            mem.append("C" if dmin < 1e-9 * lam0 else "-")
        P("   block membership (C=in A_C, -=in A_C^perp): " + " ".join(mem))
        # character support of the top modes
        for i in range(min(6, N)):
            v = V[:, i]
            vh = wht(v)
            thr = 1e-9 * np.max(np.abs(vh))
            nz = np.where(np.abs(vh) > thr)[0]
            inC = sum(1 for s in nz if s in set(Cset))
            P("   v[%d] r=%.8f : #chars(nz)=%d  of which in C=%d  top3=%s"
              % (i, r[i], len(nz), inC, list(nz[:3])))
        # slowest mode visible to Q_c = max level of A_C (excluding vacuum if present)
        evc_r = evc / lam0
        vac_in_C = bool(np.min(np.abs(evc_r - 1.0)) < 1e-9)
        if vac_in_C:
            below = evc_r[evc_r < 1 - 1e-9]
            muC = float(below.max()) if below.size else np.nan
        else:
            muC = float(evc_r.max())
        P("   vacuum 1 in A_C: %s ;  max level of A_C (non-vacuum) = %.10f  (1-mu=%.3e)"
          % (vac_in_C, muC, 1.0 - muC))
        # block-invariance self-check (numerical)
        rng = np.random.default_rng(11)
        v = rng.standard_normal(N); vh = wht(v)
        mask = np.zeros(N, dtype=bool); mask[Cset] = True
        vhC = np.where(mask, vh, 0.0); vC = wht(vhC) / N
        vhP = np.where(mask, 0.0, vh); vP = wht(vhP) / N
        for name, vv in (("A_C", vC), ("A_C^perp", vP)):
            w = T @ vv; wh = wht(w)
            if name == "A_C":
                leak = np.linalg.norm(np.where(~mask, wh, 0.0)) / np.linalg.norm(wh)
            else:
                leak = np.linalg.norm(np.where(mask, wh, 0.0)) / np.linalg.norm(wh)
            P("   invariance check T(%s): leak=%.2e" % (name, leak))
        del T, V, ev
    P("")

for L, betas, tag in [((2, 2), [0.5, 1.0, 2.0], "B-(2,2)"), ((3, 2), [0.5, 1.0], "C-(3,2)")]:
    run(L, betas, tag)

P("TOTAL elapsed %.1f s" % (time.time() - t_start))
OUT.close()
