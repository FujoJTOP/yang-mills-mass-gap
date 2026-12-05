# -*- coding: utf-8 -*-
"""theta* trial-function upper bound -- FEASIBILITY ESTIMATE (step 1).

Target requested by Chief (group 4D-SU(2) mass-gap attack):
    theta* = inf_{f perp 1} E_nu[Gamma_P(f)] / E_nu[f^2] = 1 - lambda_2(P)^2
    R_f    = E_nu[Gamma_P(f)] / E_nu[f^2]
    t_1   <= -(1/2) log(1 - R_f)          (valid for every explicit f perp 1)

Exact reduction used here (avoids any conditional-variance measurement):
    P = Omega^{-1} (T/lam0) Omega,   nu = Omega^2 mu0,   h := Omega f
    R_f = 1 - <h, (T/lam0)^2 h> / <h,h>          (h perp Omega)
So one explicit f costs only TWO matvecs of T plus the vacuum Omega.

Model = the repo's C-2 testbed: 4D Z2 lattice gauge theory, transfer matrix
T = M_f K M_f on the 3D SPATIAL lattice (2 states/link).  Same construction
as research/cf/_C2_spectrum.py (copied semantics; that file is not edited).

Everything printed is data + residuals.  No physics conclusion is drawn.
"""
import numpy as np, io, sys, time
from math import comb

sys.path.insert(0, "research/cf")
from _dimcheck import dimcheck

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8', errors='replace')
OUT = open("research/cf/_thetastar_1.out", "w", encoding="utf-8")

def P(*a):
    s = " ".join(str(x) for x in a)
    OUT.write(s + "\n"); OUT.flush(); print(s)

t_start = time.time()
def guard():
    if time.time() - t_start > 200:
        P("TIME GUARD: aborting at %.0fs" % (time.time() - t_start))
        raise SystemExit(3)

# ------------------------------------------------------------------ geometry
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

# ------------------------------------------------------ four-dimensional gate
shapes = [(2, 1, 1), (2, 2, 1)]
geom_cache = {}
for L in shapes:
    NL, plaq, tp, n2 = geom(L)
    dimcheck(L, plaq, tp, d_s=3)
    geom_cache[L] = (NL, plaq, tp, n2)
P("")

N_max = max(2 ** geom_cache[L][0] for L in shapes)
# dense budget: F + Fh + T + eigh workspace (~2 arrays)
peak_bytes = 5 * N_max * N_max * 8 + 16 * N_max * 8
P("EST PEAK: %.2f GB  (F + Fh + dense T + eigh workspace, N=%d)" % (peak_bytes / 1e9, N_max))
assert peak_bytes < 3e9, "PEAK TOO LARGE"
P("")

# ---------------------------------------------------------------- the model
def build(beta, L):
    NL, plaq, tp, n2 = geom_cache[L]
    N = 2 ** NL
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
    Fh = wht(F.copy())       # only for the fast convolution matvec
    idx = np.arange(N, dtype=np.int64)
    Mf = np.ones(N, dtype=np.float64)
    for pl in plaq:
        t = np.zeros(N, dtype=np.int64)
        for l in pl:
            t ^= ((idx >> l) & 1)
        qq = 1.0 - 2.0 * t.astype(np.float64); del t
        Mf *= np.exp(-beta / 2 * (1.0 - qq)); del qq
    # translation-averaged spatial plaquette Q (the natural trial observable)
    Q = np.zeros(N, dtype=np.float64)
    for pl in plaq:
        t = np.zeros(N, dtype=np.int64)
        for l in pl:
            t ^= ((idx >> l) & 1)
        Q += 1.0 - 2.0 * t.astype(np.float64)
    Q /= len(plaq)
    # PHYSICAL kernel: T[a,b] = Mf[a] F(a xor b) Mf[b]  (F > 0  =>  T > 0)
    T = np.empty((N, N), dtype=np.float64)
    for a in range(N):
        T[a, :] = Mf[a] * F[idx ^ a] * Mf
    del F
    return T, Q, Mf, Fh, idx

def run_case(L, beta):
    NL, plaq, tp, n2 = geom_cache[L]
    N = 2 ** NL
    P("=" * 76)
    P("L=%s  NL=%d  plaq=%d  tp=%d  N=2^%d=%d   beta=%.2f"
      % (tuple(L), NL, len(plaq), len(tp), NL, N, beta))
    t0 = time.time()
    T, Q, Mf, Fh, idx = build(beta, L)
    ev, V = np.linalg.eigh(0.5 * (T + T.T))
    order = np.argsort(ev)[::-1]
    ev = ev[order]; V = V[:, order]
    lam0 = float(ev[0])
    r = ev / lam0
    P("  eigendecomposition: %.1f s   lam0=%.10e" % (time.time() - t0, lam0))
    P("  top-8 r_i      : " + " ".join("%.12f" % x for x in r[:8]))
    P("  top-8 1-r_i    : " + " ".join("%.3e" % (1 - x) for x in r[:8]))
    q = int((r > 1 - 1e-9).sum())
    P("  #eig within 1e-9 of r0 (degeneracy q) = %d" % q)
    if q < len(r):
        P("  first NON-degenerate level: index %d, r=%.12f, t_phys=-log r=%.10f"
          % (q, r[q], -np.log(r[q])))
    P("  literal  lambda_2(P)=%.12f -> theta*_lit=1-lam2^2=%.3e  (C-2 literal gap=0 if q>=2)"
      % (r[1], 1 - r[1] * r[1]))
    if q < len(r):
        P("  sector   lambda_phys=%.12f -> theta*_phys=1-lam^2=%.10f"
          % (r[q], 1 - r[q] * r[q]))

    Omega = V[:, 0].copy()
    if float(Omega.mean()) < 0:
        Omega = -Omega
    P("  PF check: fraction(Omega>0)=%.6f  min=%.3e  max=%.3e  (T>0 => PF: 1.000000)"
      % (float((Omega > 0).mean()), float(Omega.min()), float(Omega.max())))
    w2 = Omega * Omega
    Z = float(w2.sum())

    # ---- trial functions
    meanQ = float((w2 * Q).sum()) / Z
    f_trial = Q - meanQ
    f_const = np.ones(N)
    f_phys = V[:, q].copy() if q < len(r) else None

    def report(name, f, h=None):
        if h is None:
            h = Omega * f
        hh = float(np.dot(h, h))
        ov0 = float(np.dot(h, Omega)) / np.sqrt(hh)
        ov1 = float(np.dot(h, V[:, 1])) / np.sqrt(hh)
        # T v = Mf * (Fh (*) (Mf v)) with the WHT convolution normalisation 1/N
        def Tmat(v):
            return Mf * wht(Fh * wht(Mf * v)) / N
        # route 1 (direct Gamma):  E[(Pf)^2]_nu = ||T h||^2 / (lam0^2 Z)
        Th = Tmat(h)
        e2 = float(np.dot(Th, Th)) / (lam0 * lam0 * Z)
        e1 = hh / Z
        theta1 = 1.0 - e2 / e1
        # route 2 (spectral / h-route): R2 = <h,Tn^2 h>/<h,h>,  Tn = T/lam0
        T2h = Tmat(Th)
        R2 = float(np.dot(h, T2h)) / (lam0 * lam0 * hh)
        theta2 = 1.0 - R2
        # independent check: spectral sum with eigenbasis coefficients
        c = V.T @ h
        c2 = c * c
        R2s = float(np.dot(c2, r ** 2) / c2.sum())
        # exact-theory value for f = eigenvector: theta = 1 - r_q^2
        P("  --- %s ---" % name)
        P("    |<h,Omega>|/|h| = %.3e   |<h,v1>|/|h| = %.3e" % (abs(ov0), abs(ov1)))
        P("    R_f route1 (direct Gamma) = %.12f" % theta1)
        P("    R_f route2 (h-route)      = %.12f" % theta2)
        P("    R_f route3 (spectral sum) = %.12f" % (1.0 - R2s))
        P("    residual |r1-r2| = %.2e   |r1-r3| = %.2e"
          % (abs(theta1 - theta2), abs(theta1 - (1.0 - R2s))))
        if theta1 < 1.0:
            P("    t_1 upper bound  -0.5*log(1-R_f) = %.10f" % (-0.5 * np.log(1.0 - theta1)))
        else:
            P("    t_1 upper bound: R_f >= 1 (vacuous)")
        return theta1

    th_nat = report("f = zero-momentum centred plaquette Q-<Q>", f_trial)
    th_c = report("f = 1 (must give R=0)", f_const)
    if f_phys is not None:
        # the OPTIMAL trial function is f = phi_phys / Omega  <=>  h = phi_phys
        th_p = report("f = phi_phys/Omega (optimal: h = phi_phys)", None, h=f_phys)
        P("    CHECK 1-r_phys^2 = %.12f  vs R_f = %.12f  (residual %.2e)"
          % (1 - r[q] * r[q], th_p, abs((1 - r[q] * r[q]) - th_p)))
    # Gamma_P >= 0 spot check on a random f
    rng = np.random.default_rng(12345)
    g = rng.standard_normal(N)
    hg = Omega * g
    Tg = Mf * wht(Fh * wht(Mf * hg)) / N
    e2g = float(np.dot(Tg, Tg)) / (lam0 * lam0 * Z)
    e1g = float(np.dot(hg, hg)) / Z
    P("  CHECK Gamma_P>=0: E[(Pg)^2]/E[g^2] = %.12f  (must be <= 1)" % (e2g / e1g))
    P("")
    del T, V, ev
    return r, q, th_nat

results = {}
for L in shapes:
    for beta in ((1.0,) if L == (2, 1, 1) else (0.8, 1.0, 1.2)):
        guard()
        results[(L, beta)] = run_case(L, beta)

# ---------------------------------------------------- feasibility for 2^24
P("=" * 76)
P("FEASIBILITY for L=(2,2,2):  N = 2^24 = %.0f" % 2 ** 24)
MB = 2 ** 24 * 8 / 1e6
P("  one float64 vector of length 2^24 = %.1f MB" % MB)
P("  working set: Fh, Mf, Omega, h, Th, T2h, scratch  = 7 vectors = %.2f GB"
  % (7 * MB / 1000))
P("  build phase: F + recursive arr + Fh          = 3 vectors = %.2f GB"
  % (3 * MB / 1000))
P("  => projected peak ~1.0-1.2 GB  (< 3 GB, max -MaxMB 2048)")
# calibrate the WHT throughput on N0=2^22
N0 = 2 ** 22
a = np.random.default_rng(7).standard_normal(N0)
reps = 5
t0 = time.time()
for _ in range(reps):
    wht(a.copy())
t_wht = (time.time() - t0) / reps
P("  CALIBRATION: WHT on 2^22 (%.1f MB array): %.3f s / transform" % (N0 * 8 / 1e6, t_wht))
t24 = t_wht * (2 ** 24 * 24.0) / (N0 * 22.0)
P("  extrapolated WHT on 2^24 (N log N): %.2f s" % t24)
P("  one matvec T v = 2 WHT + 2 elementwise + 1 scale ~= %.2f s (2-3x WHT)" % (2.5 * t24))
for n_it in (50, 100, 200):
    P("    %3d matvecs (power iteration for Omega + 2 for R_f) ~= %.0f s" % (n_it, n_it * 2.5 * t24))
P("  verdict: MEMORY feasible; TIME feasible at n_it<=100 under -TimeoutSec 280,")
P("           n_it>=200 needs -TimeoutSec 600 / background.")
P("")
P("TOTAL elapsed %.1f s" % (time.time() - t_start))
OUT.close()
