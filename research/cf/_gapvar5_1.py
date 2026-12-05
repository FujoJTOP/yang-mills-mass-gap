# -*- coding: utf-8 -*-
"""GAP-VAR-5: do O5/O6/O7 block the bimodal family?  Exact diagonalisation.

Testbeds (d_s = 2 spatial dims => spacetime 3D, nontrivial M_f AND K):
  A  L=(2,1)  |X|=16    4 spatial links, 2 plaquettes  -- SPEC-LITERAL
     (length-1 direction => q_P is a 2-link product; the 2 plaquettes are the
      same variable => structural degeneracy, reported)
  B  L=(2,2)  |X|=256   8 spatial links, 4 genuine 4-link plaquettes
  C  L=(3,2)  |X|=4096  12 spatial links, 6 genuine 4-link plaquettes
     (cross-check that B's atom count is not a 2x2 volume artefact)

Criterion (docs/GAP-VAR-4-REALIZABILITY-OF-ANTIFAMILY.md §4):
  Q_c measure is m-atomic <=> rank H = m.  2-atomic <=> 3x3 Hankel det = 0
  (relative to the sum of its 6 terms) AND 2x2 minor > 0.
"""
import numpy as np, io, sys, time, itertools
sys.path.insert(0, "research/cf")
from _dimcheck import dimcheck

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8', errors='replace')
OUT = open("research/cf/_gapvar5_1.out", "w", encoding="utf-8")

def P(*a):
    s = " ".join(str(x) for x in a)
    OUT.write(s + "\n"); OUT.flush(); print(s)

t_start = time.time()
def guard():
    if time.time() - t_start > 180:
        P("TIME GUARD at %.0fs" % (time.time() - t_start)); raise SystemExit(3)

def make(L, d_s):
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

def hankel3(K):
    H = np.array([[K[0], K[1], K[2]], [K[1], K[2], K[3]], [K[2], K[3], K[4]]])
    d3 = float(np.linalg.det(H))
    terms = [K[0] * K[2] * K[4], K[1] * K[3] * K[2], K[2] * K[3] * K[1],
             -K[2] ** 3, -K[0] * K[3] ** 2, -K[1] ** 2 * K[4]]
    scale = sum(abs(t) for t in terms)
    d2 = float(K[0] * K[2] - K[1] * K[1])
    return d3, d2, (abs(d3) / scale if scale > 0 else 0.0)

def two_atoms(K):
    """fit K(t)=w1 l1^t + w2 l2^t from K(0..3); return atoms and max resid on K(4..8)."""
    # K2 = s K1 - p K0 ; K3 = s K2 - p K1
    A = np.array([[K[1], -K[0]], [K[2], -K[1]]])
    rhs = np.array([K[2], K[3]])
    try:
        s, p = np.linalg.solve(A, rhs)
    except np.linalg.LinAlgError:
        return None
    disc = s * s - 4 * p
    if disc <= 0:
        return None
    l1 = (s + np.sqrt(disc)) / 2; l2 = (s - np.sqrt(disc)) / 2
    B = np.array([[1.0, 1.0], [l1, l2]])
    w1, w2 = np.linalg.solve(B, np.array([K[0], K[1]]))
    pred = [w1 * l1 ** t + w2 * l2 ** t for t in range(9)]
    resid = max(abs(pred[t] - K[t]) for t in range(4, 9)) / max(abs(K[0]), 1e-300)
    return dict(l1=l1, l2=l2, w1=w1, w2=w2, resid=resid)

eps = 0.5; eta = 0.25
Ks = [0.5 * eps * np.exp(-eps * t) + 0.25 * eta ** t for t in range(5)]
d3s, d2s, _ = hankel3(Ks)
P("SELF-CHECK synthetic 2-atom (w=0.25/0.25, lam=%.6f/%.4f): D3=%.2e  D2=%.6e" %
  (np.exp(-eps), eta, d3s, d2s))
P("")

CASES = [((2, 1), "A-spec-literal", np.unique(np.concatenate([np.linspace(0.01, 1, 50), np.linspace(1, 6, 60)]))),
         ((2, 2), "B-non-degenerate", np.unique(np.concatenate([np.linspace(0.01, 1, 55), np.linspace(1, 6, 65)]))),
         ((3, 2), "C-cross-check", np.array([0.5, 1.0]))]

for L, tag, betas in CASES:
    d_s = 2
    NL, plaq, tp, n2 = make(L, d_s)
    N = 2 ** NL
    dimcheck(L, plaq, tp, d_s=d_s)
    supp = [len(set(p)) for p in plaq]
    P("[%s] |X|=2^%d=%d  #spatial links=%d  #time links=%d  #plaquettes=%d"
      % (tag, NL, N, NL, n2, len(plaq)))
    P("[%s] distinct-link count per plaquette = %s (4 = non-degenerate)" % (tag, supp))
    peak = 6 * N * N * 8 + 64 * N * 8
    P("EST PEAK(%s): %.3f GB" % (tag, peak / 1e9))
    assert peak < 3e9, "PEAK TOO LARGE"
    idx = np.arange(N, dtype=np.int64)
    qlist = []
    for pl in plaq:
        t = np.zeros(N, dtype=np.int64)
        for l in pl:
            t ^= ((idx >> l) & 1)
        qlist.append(1.0 - 2.0 * t.astype(np.float64))
    qlist = np.array(qlist)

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

    def obs(beta):
        Mf, T = build(beta)
        ev, V = np.linalg.eigh(0.5 * (T + T.T))
        o = np.argsort(ev)[::-1]; ev = ev[o]; V = V[:, o]
        lam0 = float(ev[0]); r = ev / lam0
        Om = V[:, 0].copy()
        if Om.mean() < 0: Om = -Om
        w2 = Om * Om; Z = float(w2.sum())
        Q = qlist.sum(axis=0)
        mQ = float((w2 * Q).sum()) / Z
        Qc = Q - mQ
        h = Om * Qc
        K0 = float(np.dot(h, h)) / Z
        c = V.T @ h; w = (c * c) / (c * c).sum()
        Kt = [K0 * float(np.dot(w, r ** t)) for t in range(9)]
        return dict(lam0=lam0, r=r, Om=Om, h=h, Qc=Qc, w=w, Kt=Kt, Mf=Mf, T=T,
                    K0=K0, T1=T @ np.ones(N), Z=Z)

    P("%-8s %-13s %-13s %-13s %-13s %-8s" % ("beta", "K0=chi_zm", "D3/scale", "D2", "#atoms", "2atom_res"))
    rows = []
    for beta in betas:
        guard()
        ob = obs(beta); K = ob["Kt"]
        d3, d2, rel = hankel3(K)
        nat = int((ob["w"] > 1e-12).sum())
        ta = two_atoms(K)
        rows.append((beta, ob["K0"], rel, d2, nat, ta["resid"] if ta else np.nan))
    rows = np.array(rows)
    step = max(1, len(rows) // 8)
    for i in range(0, len(rows), step):
        P("%-8.3f %-13.5e %-13.2e %-13.4e %-13d %-8s"
          % (rows[i, 0], rows[i, 1], rows[i, 2], rows[i, 3], int(rows[i, 4]),
             ("%.1e" % rows[i, 5]) if np.isfinite(rows[i, 5]) else "n/a"))
    i0 = int(np.argmin(rows[:, 2]))
    P("min D3/scale = %.2e at beta=%.4f  (D2=%.3e, #atoms=%d)"
      % (rows[i0, 2], rows[i0, 0], rows[i0, 3], int(rows[i0, 4])))
    P("atom-count range over beta grid: min=%d max=%d"
      % (int(rows[:, 4].min()), int(rows[:, 4].max())))
    P("")

    for beta in (betas[len(betas) // 3], betas[len(betas) // 2]):
        ob = obs(beta); K = ob["Kt"]
        d3, d2, rel = hankel3(K)
        ta = two_atoms(K)
        nat = int((ob["w"] > 1e-12).sum())
        P("detail %s beta=%.3f: #atoms=%d  D3/scale=%.2e  D2=%.3e" % (tag, beta, nat, rel, d2))
        P("   K(0..4) = " + " ".join("%.8e" % x for x in K[:5]))
        if ta:
            P("   2-atom fit: lam=(%.8f, %.8f) w=(%.6f, %.6f); predict K4..K8 resid=%.2e"
              % (ta["l1"], ta["l2"], ta["w1"], ta["w2"], ta["resid"]))
        v = ob["h"]; lam0 = ob["lam0"]; Z = ob["Z"]; Km = []
        for t in range(5):
            Km.append(float(np.dot(ob["h"], v)) / Z); v = ob["T"] @ v / lam0
        P("   matvec-vs-spectral resid/max = %.2e"
          % (max(abs(K[t] - Km[t]) for t in range(5)) / abs(K[0])))
        T1 = ob["T1"]
        P("   O5: ||T1-mean||/||T1|| = %.4e" % (np.linalg.norm(T1 - T1.mean()) / np.linalg.norm(T1)))
        t = np.tanh(beta / 2); pred = np.ones(N)
        for q in qlist: pred *= (1.0 + t * q)
        ratio = ob["Mf"] / pred
        P("   O6: max|f/prod(1+t q_P)-const|/const = %.2e" % (np.max(np.abs(ratio - ratio.mean())) / ratio.mean()))
        chat = wht(ob["Qc"])
        nz = np.where(np.abs(chat) > 1e-10 * np.max(np.abs(chat)))[0]
        P("   O7: #nonzero Q_c characters = %d / %d" % (len(nz), N))
        P("")

P("TOTAL elapsed %.1f s" % (time.time() - t_start))
OUT.close()
