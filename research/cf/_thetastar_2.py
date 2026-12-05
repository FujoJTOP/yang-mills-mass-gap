# -*- coding: utf-8 -*-
"""C-2 numerical convention, round 2: t_op / t_Q separated (F-kernel).

Model (physical): 4D Z2 lattice gauge theory, transfer matrix
    T = M_f K M_f,   K(u,u') = F(u xor u'),   F > 0   (PF: unique vacuum)
acting on the 3D SPATIAL lattice (2 states/link).  Dense exact diagonalisation.

Objects (verbatim from the round-2 convention):
    Pi = 1 - |1><1|_nu,   Q_c = Pi Q = Q - E_nu[Q]
    K(t) = ||P^{t/2} Q_c||^2_nu = <Q_c, P^t Q_c>_nu,   P = Omega^{-1} T Omega
    t_op = -log(lambda_2(P))          (all channels, 2nd eigenvalue)
    t_Q  = -log(mu_Q),  mu_Q = max{lambda_n : weight_n(Q_c) != 0}  (Q_c channel)
    K(0) = chi_zm   (zero-momentum susceptibility, NOT Var(q))

Also checked:  K_OS(t) := <q(0), P^t q_tot>_nu - <q(0)><q_tot>  equals
|plaq| * K(t)  (the factor |plaq| is printed explicitly).

No vMF moment is used anywhere in this script.
"""
import numpy as np, io, sys, time

sys.path.insert(0, "research/cf")
from _dimcheck import dimcheck

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8', errors='replace')
OUT = open("research/cf/_thetastar_2.out", "w", encoding="utf-8")

def P(*a):
    s = " ".join(str(x) for x in a)
    OUT.write(s + "\n"); OUT.flush(); print(s)

t_start = time.time()
def guard():
    if time.time() - t_start > 200:
        P("TIME GUARD: aborting at %.0fs" % (time.time() - t_start))
        raise SystemExit(3)

def geom(L):
    Lx, Ly, Lz = L
    n2 = Lx * Ly * Lz
    def sid(x, y, z): return (x * Ly + y) * Lz + z
    def lid(x, y, z, d): return d * n2 + sid(x % Lx, y % Ly, z % Lz)
    NL = 3 * n2
    plaq, tp = [], []
    for x in range(Lx):
        for y in range(Ly):
            for z in range(Lz):
                for (a, b) in ((0, 1), (0, 2), (1, 2)):
                    e1 = [0, 0, 0]; e2 = [0, 0, 0]; e1[a] = 1; e2[b] = 1
                    plaq.append([lid(x, y, z, a),
                                 lid(x + e1[0], y + e1[1], z + e1[2], b),
                                 lid(x, y, z, b),
                                 lid(x + e2[0], y + e2[1], z + e2[2], a)])
                for d, dd in enumerate(((1, 0, 0), (0, 1, 0), (0, 0, 1))):
                    tp.append((sid(x, y, z),
                               sid((x + dd[0]) % Lx, (y + dd[1]) % Ly, (z + dd[2]) % Lz),
                               lid(x, y, z, d)))
    return NL, plaq, tp, n2

def wht(a):
    n = a.size; h = 1
    while h < n:
        v = a.reshape(-1, 2, h)
        t = v[:, 0, :] - v[:, 1, :]
        v[:, 0, :] += v[:, 1, :]
        v[:, 1, :] = t
        h *= 2
    return a

L = (2, 2, 1)
NL, plaq, tp, n2 = geom(L)
dimcheck(L, plaq, tp, d_s=3)
N = 2 ** NL
peak_bytes = 5 * N * N * 8 + 32 * N * 8
P("EST PEAK: %.2f GB  (F + Fh + dense T + eigh workspace, N=%d)" % (peak_bytes / 1e9, N))
assert peak_bytes < 3e9, "PEAK TOO LARGE"
P("")

def build(beta):
    F = np.zeros(N, dtype=np.float64)
    for u0 in range(2 ** n2):
        u0d = [(u0 // (2 ** s)) % 2 for s in range(n2)]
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
    Fh = wht(F.copy())
    idx = np.arange(N, dtype=np.int64)
    qs = []
    for pl in plaq:
        t = np.zeros(N, dtype=np.int64)
        for l in pl:
            t ^= ((idx >> l) & 1)
        qs.append(1.0 - 2.0 * t.astype(np.float64))
    Mf = np.ones(N, dtype=np.float64)
    for q in qs:
        Mf *= np.exp(-beta / 2.0 * (1.0 - q))
    T = np.empty((N, N), dtype=np.float64)
    for a in range(N):
        T[a, :] = Mf[a] * F[idx ^ a] * Mf
    return T, Fh, qs

def wmean(w2, Z, f):
    return float((w2 * f).sum()) / Z

P("%-6s %-14s %-14s %-16s %-14s" % ("beta", "lam2/lam0", "t_op", "t_Q (Q_c channel)", "K(0)=chi_zm"))
rows = []
for beta in (0.8, 1.0, 1.2):
    guard()
    T, Fh, qs = build(beta)
    ev, V = np.linalg.eigh(0.5 * (T + T.T))
    order = np.argsort(ev)[::-1]
    ev = ev[order]; V = V[:, order]
    lam0 = float(ev[0]); r = ev / lam0
    Omega = V[:, 0].copy()
    if Omega.mean() < 0:
        Omega = -Omega
    w2 = Omega * Omega; Z = float(w2.sum())
    npl = len(qs)

    q_tot = np.sum(qs, axis=0)
    Q = q_tot / npl
    mQ = wmean(w2, Z, Q)
    h = Omega * (Q - mQ)
    b0 = float(np.dot(h, h)) / Z

    c = V.T @ h
    w = (c * c) / (c * c).sum()
    P("=" * 78)
    P("beta=%.2f   lam0=%.10e   N=%d" % (beta, lam0, N))
    P("  top-6 r_n            : " + " ".join("%.12f" % x for x in r[:6]))
    P("  weight_n(Q_c) n=0..5 : " + " ".join("%.3e" % x for x in w[:6]))
    P("  sum weight n>=1      : %.15f  (must be 1)" % (1.0 - w[0]))
    t_op = -np.log(r[1])
    P("  t_op = -log(lam2/lam0) = %.12f" % t_op)
    tq_ref = None
    for tol in (1e-28, 1e-24, 1e-18, 1e-12):
        cand = [n for n in range(1, len(r)) if w[n] > tol]
        if not cand:
            continue
        nstar = max(cand, key=lambda n: r[n])
        mu = float(r[nstar])
        P("  mu_Q(tol=%.0e) = %.12f   t_Q = %.12f   (slowest mode n=%d)"
          % (tol, mu, -np.log(mu), nstar))
        if tol == 1e-24:
            tq_ref = -np.log(mu)
    tqs = []
    for k in range(3):
        qk = np.array([qs[i] for i in range(npl) if i % 3 == k]).mean(axis=0)
        mk = wmean(w2, Z, qk)
        hk = Omega * (qk - mk)
        ck = V.T @ hk
        wk = (ck * ck) / (ck * ck).sum()
        cand = [n for n in range(1, len(r)) if wk[n] > 1e-24]
        nstar = max(cand, key=lambda n: r[n])
        tqs.append(-np.log(r[nstar]))
        P("  orientation k=%d: t_Q=%.12f  w(toron n=1)=%.2e" % (k, tqs[-1], wk[1]))
    P("  per-orientation t_Q spread = %.2e" % (max(tqs) - min(tqs)))

    # (a) b(t) by matvec vs spectral sum
    Tn = lambda v: T @ v / lam0
    v = h.copy(); b = []
    for t in range(7):
        b.append(float(np.dot(h, v)) / Z)
        v = Tn(v)
    bs = [b0 * float(np.dot(w, r ** t)) for t in range(7)]
    res_spec = max(abs(b[t] - bs[t]) for t in range(7)) / b0
    P("  b(t) t=0..6 (matvec) : " + " ".join("%.8e" % x for x in b))
    P("  max |b_matvec-b_spectral|/b(0) = %.2e" % res_spec)

    # (b) OS formula, PER ORIENTATION:
    #     Sum_y Cov(q0, P^t q_y)  ==  <v_k, P^t v_k>,   v_k = (1/2) Sum_{y in orbit k} q_y
    m0 = wmean(w2, Z, qs[0])
    res_os = 0.0
    kos0 = []
    for k in range(3):
        orb = [i for i in range(npl) if i % 3 == k]
        q0k = qs[orb[0]]
        qtot_k = np.sum([qs[i] for i in orb], axis=0)
        mk = wmean(w2, Z, qtot_k)
        m0k = wmean(w2, Z, q0k)
        vk = 0.5 * qtot_k
        hk = Omega * (vk - 0.5 * mk)
        g0 = Omega * q0k
        gk = Omega * qtot_k
        OS = []; BV = []
        vt = gk.copy(); wt = hk.copy()
        for t in range(7):
            OS.append(float(np.dot(g0, vt)) / Z - m0k * mk)
            BV.append(float(np.dot(hk, wt)) / Z)
            vt = Tn(vt); wt = Tn(wt)
        rk = max(abs(OS[t] - BV[t]) for t in range(7)) / max(abs(x) for x in OS)
        res_os = max(res_os, rk)
        kos0.append(OS[0])
        P("  orbit k=%d: K_OS(t)=%s" % (k, " ".join("%.6e" % x for x in OS)))
        P("           |K_OS-<v,P^t v>|/max = %.2e   K_OS(0)=%.10e  <v,v>=%.10e"
          % (rk, OS[0], BV[0]))
    P("  12-average b(0)=%.6e ; orbit K_OS(0)/12 = %s  (ratios %.3f/%.3f/%.3f)"
      % (b0, "/".join("%.4e" % (x / npl) for x in kos0),
         kos0[0] / npl / b0, kos0[1] / npl / b0, kos0[2] / npl / b0))
    P("")
    rows.append((beta, float(r[1]), t_op, tq_ref, b0, res_spec, res_os))
    del T, V, ev

P("=" * 78)
P("SUMMARY   L=(2,2,1) = 'L=2 true value' only; NOT C-2 evidence.")
P("          window: beta_* ~ 0.26, xi(1.5) ~ 57")
P("%-6s %-16s %-16s %-14s %-12s %-12s" % ("beta", "t_op", "t_Q", "K(0)=chi_zm", "res_b", "res_OS"))
for row in rows:
    P("%-6.2f %-16.10f %-16.10f %-14.6e %-12.2e %-12.2e"
      % (row[0], row[2], row[3], row[4], row[5], row[6]))

P("")
P("=" * 78)
P("L=(2,2,2): N=2^24=16,777,216; one f64 vector = %.1f MB" % (2 ** 24 * 8 / 1e6))
P("  MEMORY: Fh,Mf,Omega,h,work,q_tot,gt ~ 8 vectors = %.2f GB  -> OK (<3 GB)"
  % (8 * 2 ** 24 * 8 / 1e9))
P("  TIME: t_op needs lambda2; measured lam2/lam0 = 1-6.7e-4 (beta=1) =>")
P("        Krylov separation of the two top modes needs ~O(1/6.7e-4) ~ 1.5e3 matvecs;")
P("        measured matvec ~2.2 s => ~3.3e3 s >> 280 s  =>  NOT FEASIBLE in one <=5 min job.")
P("        t_Q needs Omega as well (same bottleneck) => same verdict.")
P("  If run as a background job (>1 h): memory 1.0-1.2 GB, time ~1 h.")
P("")
P("TOTAL elapsed %.1f s" % (time.time() - t_start))
OUT.close()
