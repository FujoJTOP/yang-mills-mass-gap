# -*- coding: utf-8 -*-
"""
C2ATTACK-34 probe: lemma K.

K: G > 0 on [-1,1], log G concave in u=cos(theta)  ==>  H = G * rho_beta is also
   cos-concave, i.e.  (log H)''(u) <= 0 on (-1,1).

Two independent numerical routes for H:
 (A) spectral:  H(u) = sum_n g_n r_n T_n(u),  r_n = I_n(beta)/I_0(beta)  (exact, [T])
 (B) kernel quadrature:  H(u) = (1/(pi I0)) int_0^pi K(theta,psi) G(cos psi) dpsi,
     K = e^{beta cos(theta)cos(psi)} cosh(beta sin(theta) sin(psi))    (exact, [T])

Criterion: Q(theta) := L'' - L' cot(theta) = sin^2(theta) (log H)''(u)  <= 0.
"""
import time, sys
t0 = time.time()
LIM = 215.0
def guard(lim=LIM):
    if time.time() - t0 > lim:
        print("TIME GUARD: abort at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

import numpy as np
import mpmath as mp
mp.mp.dps = 40

print("EST PEAK: %.3f GB (max array 4096x4096 float64; no list accumulations)"
      % ((4096 * 4096 * 8) / 1e9))

# ---------------------------------------------------------------- Bessel ratios
_RAT = {}
def bessel_ratios(beta, ntop):
    """r_n = I_n(beta)/I_0(beta), Miller backward recurrence in mpmath (stable)."""
    key = (round(float(beta), 12), int(ntop))
    if key in _RAT:
        return _RAT[key]
    b = mp.mpf(beta)
    if ntop <= 0:
        arr = np.array([1.0])
    else:
        I = [mp.mpf(0)] * (ntop + 2)
        I[ntop] = mp.mpf(1)
        for n in range(ntop, 0, -1):
            I[n - 1] = I[n + 1] + (2 * n / b) * I[n]
        I0 = I[0]
        arr = np.array([float(I[n] / I0) for n in range(ntop + 1)])
    _RAT[key] = arr
    return arr

def ntop_for(beta, ndeg):
    return max(int(ndeg), int(3.0 * beta) + 100)

# ---------------------------------------------------------------- route A
def cheb_coeffs(fval, deg, N=None):
    """Chebyshev coefficients g_0..g_deg of f (DCT; exact for polynomial deg<N)."""
    N = max(N or 0, deg + 12, 64)
    j = np.arange(N)
    th = np.pi * (j + 0.5) / N
    val = fval(np.cos(th))
    g = np.empty(deg + 1)
    for n in range(deg + 1):
        g[n] = (2.0 / N) * np.dot(val, np.cos(n * th))
    g[0] *= 0.5
    return g

def Q_series(g, beta, theta):
    """Q(theta) from H(u)=sum g_n r_n T_n(u).  Returns Q, (logH)''(u)."""
    ntop = len(g) - 1
    r = bessel_ratios(beta, ntop_for(beta, ntop))
    r = r[: ntop + 1]
    h = g * r
    n = np.arange(ntop + 1, dtype=float)
    C = np.cos(np.outer(theta, n))
    S = np.sin(np.outer(theta, n))
    F = C @ h
    Fp = -(S @ (n * h))
    Fpp = -(C @ (n * n * h))
    Lp = Fp / F
    cot = np.cos(theta) / np.sin(theta)
    Q = Fpp / F - Lp * Lp - Lp * cot
    Qd = Q / np.sin(theta) ** 2
    return Q, Qd

def thgrid(M=400, extra=(1e-3, 3e-3, 1e-2, 0.03, 0.1)):
    th = np.pi * (np.arange(M) + 0.5) / M
    th = np.concatenate([np.array(sorted(extra)), th, np.pi - np.array(sorted(extra))[::-1]])
    return np.sort(th)

# ---------------------------------------------------------------- route B
def GL(N):
    return np.polynomial.legendre.leggauss(N)

def Q_quad(Gfun, beta, theta, breaks, nq=40):
    """Q from the exact kernel formula; breaks = psi breakpoints (include 0, pi)."""
    x, w = GL(nq)
    I0 = float(mp.besseli(0, mp.mpf(beta)))
    c = np.cos(theta)[:, None]
    s = np.sin(theta)[:, None]
    M = len(theta)
    F = np.zeros(M); Fp = np.zeros(M); Fpp = np.zeros(M)
    br = sorted(set([float(b) for b in breaks]))
    for a, b in zip(br[:-1], br[1:]):
        if b - a < 1e-14:
            continue
        psi = 0.5 * (b - a) * x + 0.5 * (a + b)
        wt = 0.5 * (b - a) * w
        C = np.cos(psi)[None, :]
        S = np.sin(psi)[None, :]
        Gv = Gfun(np.cos(psi))[None, :]
        eA = np.exp(beta * c * C)
        ch = np.cosh(beta * s * S)
        sh = np.sinh(beta * s * S)
        K = eA * ch
        Kt = eA * (-beta * s * C * ch + beta * c * S * sh)
        Ktt = (eA * ch * (beta ** 2 * s ** 2 * C ** 2 + beta ** 2 * c ** 2 * S ** 2 - beta * c * C)
               + eA * sh * (-2 * beta ** 2 * s * c * C * S - beta * s * S))
        fac = 1.0 / (np.pi * I0)
        F += fac * ((K * Gv) @ wt)
        Fp += fac * ((Kt * Gv) @ wt)
        Fpp += fac * ((Ktt * Gv) @ wt)
    Lp = Fp / F
    cot = np.cos(theta) / np.sin(theta)
    Q = Fpp / F - Lp * Lp - Lp * cot
    return Q, Q / np.sin(theta) ** 2

def Q_quad_direct(fval_G, beta, theta, nq=120):
    """Slow reference: direct definition H = int G(cos(theta-phi)) rho_beta(phi) dphi."""
    x, w = GL(nq)
    phi = np.pi * x  # [-pi, pi]
    wt = np.pi * w
    I0 = float(mp.besseli(0, mp.mpf(beta)))
    rho = np.exp(beta * np.cos(phi)) / (2 * np.pi * I0)
    out = np.zeros(len(theta))
    for j, th in enumerate(theta):
        out[j] = np.dot(fval_G(np.cos(th - phi)) * rho, wt)
    return out

# ---------------------------------------------------------------- families
def poly_G(cs, ds):
    """G(u) = prod_j (c_j + d_j u): returns fval(u-array), breakpoints(empty), label."""
    def fval(u):
        v = np.ones_like(u, dtype=float)
        for c, d in zip(cs, ds):
            v = v * (c + d * u)
        return v
    lab = " ".join("(%.3f%+.3f u)" % (c, d) for c, d in zip(cs, ds))
    return fval, [], lab

def exp_G(alphas, ts, gam, delta):
    """G = exp(-V), V(u) = gam/2 u^2 + delta u + sum_j a_j |u - t_j|   (convex V)."""
    def V(u):
        v = 0.5 * gam * u * u + delta * u
        for a, t in zip(alphas, ts):
            v = v + a * np.abs(u - t)
        return v
    def fval(u):
        return np.exp(-V(u))
    br = [0.0] + sorted([np.arccos(t) for t in ts if -1 < t < 1]) + [np.pi]
    lab = "V: a=%s t=%s gam=%.4g del=%.4g" % (np.round(alphas, 4), np.round(ts, 4), gam, delta)
    return fval, br, lab

# ---------------------------------------------------------------- checks
print("\n=== [V] validation ===")
th = thgrid(200)

# V1: G == 1  => H == 1, Q == 0
g1 = cheb_coeffs(lambda u: np.ones_like(u), 0)
Q, _ = Q_series(g1, 2.3, th)
print("V1 G=1                 : max|Q| = %.3e (beta=2.3)" % np.max(np.abs(Q)))

# V2: kernel total mass  int Lambda(u,w) dw = 1  via route B with G==1
Qq, _ = Q_quad(lambda u: np.ones_like(u), 2.3, th, [0.0, np.pi])
print("V2 B-route G=1         : max|Q| = %.3e  (kernel mass = 1 check)" % np.max(np.abs(Qq)))

# V3: G = e^{kappa u}: closed form Q = lam^2 beta^2 sin^2(theta)/R^3 (R h'(R) - h(R))
def Q_exact_exp(kappa, beta, theta):
    R = np.sqrt(beta ** 2 + kappa ** 2 + 2 * beta * kappa * np.cos(theta))
    # h(z) = I1/I0 via mpmath-free stable formula using series of ratios: use scipy-free mpmath
    out = np.empty(len(theta))
    for j, Rj in enumerate(R):
        z = mp.mpf(float(Rj))
        h = mp.besseli(1, z) / mp.besseli(0, z)
        hp = 1 - h / z - h * h
        out[j] = kappa ** 2 * beta ** 2 * np.sin(theta[j]) ** 2 / float(Rj) ** 3 * float(Rj * hp - h)
    return out

for kappa, beta in [(1.0, 2.3), (5.0, 10.0), (0.3, 0.5)]:
    g = cheb_coeffs(lambda u, k=kappa: np.exp(k * u), 60)
    Qa, _ = Q_series(g, beta, th)
    Qe = Q_exact_exp(kappa, beta, th)
    print("V3 G=e^{%.1f u}, b=%.1f : max|Q_A - Q_exact| = %.3e ; max Q_A = %.6e"
          % (kappa, beta, np.max(np.abs(Qa - Qe)), np.max(Qa)))

# V4: route A on P_1 (=e^{beta u}/I0) must reproduce P_2 and C2ATTACK-32 T1 (m=2)
def P1_G(beta):
    return lambda u: np.exp(beta * u) / float(mp.besseli(0, mp.mpf(beta)))
for beta, target in [(2.3, -8.56e-4), (10.0, -4.68e-3), (1.0, -1.82e-4)]:
    g = cheb_coeffs(P1_G(beta), ntop_for(beta, 0) if False else 80)
    Qa, _ = Q_series(g, beta, th)
    print("V4 G=P_1 beta=%.1f      : max Q = %.6e   (C2ATTACK-32 T1 m=2 row: %.2e)"
          % (beta, np.max(Qa), target))

# V5: route A vs route B on a generic log-concave G
gfun, br, lab = exp_G([1.7, 0.4], [0.3, -0.6], 0.9, -1.2)
Qa, _ = Q_series(cheb_coeffs(gfun, 220), 2.3, th)
Qb, _ = Q_quad(gfun, 2.3, th, br)
print("V5 A vs B (exp-G)       : max|Q_A-Q_B| = %.3e" % np.max(np.abs(Qa - Qb)))

# V6: small-beta expansion  (log H)'' = beta^2/TD + O(beta^3)
def TD(fval, nq=400):
    """Turán defect: (Gbar * avg((2w^2-1)G) - avg(wG)^2)/Gbar^2, arcsine avg."""
    x, w = GL(nq)
    psi = np.pi * (x + 1) / 2
    wt = np.pi * w / 2
    Gv = fval(np.cos(psi))
    om = 1.0 / np.pi
    Gb = om * np.dot(Gv, wt)
    A1 = om * np.dot(np.cos(psi) * Gv, wt)
    B1 = om * np.dot(0.5 * (2 * np.cos(psi) ** 2 - 1) * Gv, wt)
    return (2 * Gb * B1 - A1 * A1) / Gb ** 2

fval, br, lab = poly_G([1.0, 0.7], [0.5, -0.4])
g = cheb_coeffs(fval, 3)
b_small = 1e-3
Qa, Qd = Q_series(g, b_small, th)
sel = np.sin(th) ** 2 > 0.99
print("V6 small-beta check     : (logH)''/beta^2 = %.8e  vs TD = %.8e"
      % (np.median(Qd[sel]) / b_small ** 2, TD(fval)))

guard()

# ---------------------------------------------------------------- T: required table
print("\n=== [T] required table: max_u (log(G*rho_beta))''(u) ===")
print("(criterion: <= 0 ; also print max_theta Q = sin^2 theta (log H)'' )")
betas_tab = [0.1, 1.0, 2.3, 10.0, 50.0]
tab_G = [
    ([1.0], [0.9]),
    ([1.0], [-0.9]),
    ([0.5], [0.5]),
    ([0.05], [0.95]),
    ([1.0, 1.0], [0.9, -0.9]),
    ([1.0, 1.0], [0.5, 0.5]),
    ([1.0, 1.0], [0.9, -0.3]),
    ([0.5, 0.5], [0.5, 0.5]),
    ([1.0, 1.0, 1.0], [0.9, -0.9, 0.3]),
    ([1.0, 1.0, 1.0], [0.6, 0.6, 0.6]),
    ([1.0, 1.0, 1.0, 1.0], [0.9, 0.9, -0.9, -0.9]),
    ([1.0, 1.0, 1.0, 1.0], [0.9, -0.9, 0.5, -0.5]),
    ([1.0, 1.0, 1.0, 1.0], [0.8, 0.8, 0.8, 0.8]),
    ([1.0, 1.0, 1.0, 1.0], [0.95, 0.95, -0.95, -0.95]),
]
ntab = len(tab_G)
Mtab = np.zeros((ntab, len(betas_tab)))
for i, (cs, ds) in enumerate(tab_G):
    fval, br, lab = poly_G(cs, ds)
    g = cheb_coeffs(fval, len(ds))
    row = []
    for j, beta in enumerate(betas_tab):
        Q, Qd = Q_series(g, beta, th)
        row.append(np.max(Qd))
        Mtab[i, j] = np.max(Qd)
    print("  %-2d %-58s : %s" % (i, lab, "  ".join("%+.3e" % v for v in row)))
print("  betas:", betas_tab)
print("  GLOBAL MAX over table = %.6e" % np.max(Mtab))

guard()

# ---------------------------------------------------------------- S: random search
print("\n=== [S] random adversarial search for (log H)'' > 0 ===")
rng = np.random.default_rng(20261130)
TH = thgrid(300)
best = []
viol = 0
Ntr = 0
for trial in range(1400):
    guard()
    kind = rng.integers(0, 3)
    beta = float(10 ** rng.uniform(np.log10(0.05), np.log10(60.0)))
    if kind == 0:  # products of affine factors
        k = int(rng.integers(1, 5))
        cs = 10 ** rng.uniform(-1.6, 0.4, size=k)
        ds = cs * np.tanh(rng.uniform(-4.0, 4.0, size=k))
        fval, br, lab = poly_G(cs, ds)
        deg = k
        g = cheb_coeffs(fval, deg)
        Q, Qd = Q_series(g, beta, TH)
    else:          # general convex V (piecewise linear + quadratic)
        J = int(rng.integers(0, 4))
        alphas = 10 ** rng.uniform(-1.0, 2.0, size=J)
        ts = rng.uniform(-1, 1, size=J)
        gam = 10 ** rng.uniform(-1.0, 1.5)
        delta = rng.uniform(-14, 14)
        fval, br, lab = exp_G(list(alphas), list(ts), gam, delta)
        Q, Qd = Q_quad(fval, beta, TH, br)
    Ntr += 1
    mx = float(np.max(Qd))
    if mx > 1e-9:
        viol += 1
        print("  *** VIOLATION ***  Qdmax=%.3e beta=%.4g %s" % (mx, beta, lab))
    best.append((mx, beta, lab, kind))
best.sort(reverse=True)
print("  trials=%d  violations(Qd>1e-9)=%d" % (Ntr, viol))
print("  worst 8 (closest to violation):")
for mx, beta, lab, kind in best[:8]:
    print("     Qdmax=%+.4e  beta=%7.3f  kind=%d  %s" % (mx, beta, kind, lab))

# ---------------------------------------------------------------- TD: Turán necessary condition
print("\n=== [F] second-order necessary condition (beta->0): TD(G) <= 0 ===")
print("   TD = [Gbar*avg((2w^2-1)G) - avg(wG)^2]/Gbar^2  (must be <= 0 if K holds)")
worstTD = -1e9
worstlab = ""
Ntd = 0
for trial in range(2500):
    guard()
    kind = int(rng.integers(0, 2))
    if kind == 0:
        k = int(rng.integers(1, 5))
        cs = 10 ** rng.uniform(-2.0, 0.5, size=k)
        ds = cs * np.tanh(rng.uniform(-5.0, 5.0, size=k))
        fval, br, lab = poly_G(cs, ds)
    else:
        J = int(rng.integers(0, 4))
        alphas = 10 ** rng.uniform(-1.5, 2.5, size=J)
        ts = rng.uniform(-1, 1, size=J)
        gam = 10 ** rng.uniform(-2.0, 2.0)
        delta = rng.uniform(-20, 20)
        fval, br, lab = exp_G(list(alphas), list(ts), gam, delta)
    v = TD(fval)
    Ntd += 1
    if v > worstTD:
        worstTD, worstlab = v, lab
    if v > 1e-10:
        print("  *** TD > 0 ***  TD=%.3e  %s" % (v, lab))
print("  trials=%d   max TD = %+.4e   (%s)" % (Ntd, worstTD, worstlab))

# ---------------------------------------------------------------- extra: beta sweep on a sharp log-concave G
print("\n=== [X] beta-sweep on adversarial shapes (max Q over beta grid) ===")
Xlist = [
    ("e^{-30|u|}",      exp_G([30.0], [0.0], 0.0, 0.0)),
    ("e^{-30|u-0.5|}",  exp_G([30.0], [0.5], 0.0, 0.0)),
    ("e^{-100|u+0.7|}", exp_G([100.0], [-0.7], 0.0, 0.0)),
    ("e^{-5u^2}",       exp_G([], [], 10.0, 0.0)),
    ("e^{-200u^2}",     exp_G([], [], 400.0, 0.0)),
    ("e^{-8|u-0.9|}",   exp_G([8.0], [0.9], 0.0, 0.0)),
    ("1_{u>0} (M=400)", exp_G([400.0], [0.0], 0.0, 0.0)),
    ("1_{u>0.5}(M=400)", exp_G([400.0], [0.5], 0.0, 0.0)),
]
bgrid = np.array([0.01, 0.03, 0.1, 0.3, 1.0, 2.0, 3.0, 5.0, 8.0, 12.0, 20.0, 35.0, 60.0, 100.0, 200.0])
for name, (fval, br, lab) in Xlist:
    row = []
    for beta in bgrid:
        Q, Qd = Q_quad(fval, float(beta), TH, br, nq=48)
        row.append(np.max(Qd))
    print("  %-18s : max=%+.3e  at beta=%.3g ; row=%s"
          % (name, max(row), bgrid[int(np.argmax(row))], " ".join("%+.1e" % v for v in row)))

print("\nDONE  elapsed = %.1f s" % (time.time() - t0))
