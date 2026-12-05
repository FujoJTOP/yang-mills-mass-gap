# -*- coding: utf-8 -*-
"""R_B measurement (v2, algorithm changed after MEMORY-KILL).

Fast matvec T v = Mf * WHT(Fh * WHT(Mf v)) / N  (no dense 4096^2 matrix),
Omega from sparse eigsh.  Memory ~ few vectors of length N.
"""
import numpy as np
import scipy.sparse.linalg as spla
import io, sys, time, itertools
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8', errors='replace')
OUT = open("research/cf/_rb_1.out", "w", encoding="utf-8")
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

def wht(a):
    n = a.size; h = 1
    while h < n:
        v = a.reshape(-1, 2, h)
        t = v[:, 0, :] - v[:, 1, :]
        v[:, 0, :] += v[:, 1, :]; v[:, 1, :] = t
        h *= 2
    return a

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
neg = (q < 0).astype(np.float64)
P("GATE: d_s=2 (3D), L=(3,2): NL=%d, N=%d, #plaquettes=%d ; fast matvec + eigsh" % (NL, N, len(plaq)))
P("EST PEAK: 0.01 GB  (vectors of length N only)")
P("")

def omega(beta):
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
    Fh = wht(F.copy())
    def mv(v):
        return Mf * wht(Fh * wht(Mf * v)) / N
    A = spla.LinearOperator((N, N), matvec=mv, dtype=np.float64)
    val, vec = spla.eigsh(A, k=1, which='LA', ncv=12, tol=1e-12, maxiter=500)
    Om = vec[:, 0].copy()
    if Om.mean() < 0: Om = -Om
    w = Om * Om; w /= w.sum()
    return w, float(val[0])

def private_ok(B):
    choices = [list(dict.fromkeys(plaq[P])) for P in B]
    for combo in itertools.product(*choices):
        if len(set(combo)) < len(combo): continue
        bad = False
        for pl in plaq:
            s = set(pl)
            if sum(1 for l in combo if l in s) >= 2:
                bad = True; break
        if not bad: return True
    return False

subsets = {k: list(itertools.combinations(range(len(plaq)), k)) for k in (2, 3, 4)}
P("%-8s %-5s %-8s %-14s %-14s %-14s %-14s %-10s" %
  ("beta", "|B|", "#sets", "R_min", "R_med", "R_max", "bound_factor", "#private"))
for beta in (1.0 / 9, 0.5, 1.0, 2.0, 3.0):
    w, lam = omega(beta)
    mu1 = np.array([float((w * neg[Pi]).sum()) for Pi in range(len(plaq))])
    for k in (2, 3, 4):
        vals = []; npriv = 0
        for B in subsets[k]:
            prod = np.ones(N)
            for Pi in B: prod *= neg[Pi]
            mB = float((w * prod).sum())
            vals.append(mB / np.prod([mu1[Pi] for Pi in B]))
            if private_ok(B): npriv += 1
        vals = np.array(vals)
        bf = float(np.exp((k - 1) * beta) * beta ** (-k / 2.0))
        P("%-8.4f %-5d %-8d %-14.6e %-14.6e %-14.6e %-14.6e %-10d"
          % (beta, k, len(vals), vals.min(), np.median(vals), vals.max(), bf, npriv))
    P("   lam0=%.6e  mu1 = %s" % (lam, " ".join("%.6e" % x for x in mu1)))
P("")
P("SELF-CHECKS")
P("  R_B measured directly from nu = Omega^2 mu0 (no factorisation assumption)")
P("  private-link condition checked by brute force over (l_P in P) assignments")
P("TOTAL %.1f s" % (time.time() - t0))
OUT.close()
