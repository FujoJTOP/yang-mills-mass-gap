# -*- coding: utf-8 -*-
"""
C2ATTACK-34 probe 2.

(a) required table in the convention  max_u (log H)''(u)  (criterion <= 0)
(b) adversarial hill-climb: can (log H)'' be pushed positive?
(c) "sequence theorem" test: does ANY log-concave multiplier sequence preserve cos-concavity?
(d) Poisson-kernel sibling of K (lambda_n = rho^n)
(e) high-precision (mpmath, dps=60) cross-check of two table entries via the direct definition
"""
import time, sys
t0 = time.time()
LIM = 215.0
def guard(lim=LIM):
    if time.time() - t0 > lim:
        print("TIME GUARD: abort at %.0fs" % (time.time() - t0)); raise SystemExit(3)

import numpy as np
import mpmath as mp
mp.mp.dps = 45
print("EST PEAK: %.3f GB" % ((4096 * 4096 * 8) / 1e9))

_RAT = {}
def bessel_ratios(beta, ntop):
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

def cheb_coeffs(fval, deg, N=None):
    N = max(N or 0, deg + 12, 64)
    j = np.arange(N)
    th = np.pi * (j + 0.5) / N
    val = fval(np.cos(th))
    g = np.empty(deg + 1)
    for n in range(deg + 1):
        g[n] = (2.0 / N) * np.dot(val, np.cos(n * th))
    g[0] *= 0.5
    return g

def Q_of_series(g, lam, theta):
    """H = sum_n lam_n g_n T_n ; returns Q = L''-L'cot, and (log H)''(u) = Q/sin^2."""
    ntop = len(g) - 1
    h = g * lam[: ntop + 1]
    n = np.arange(ntop + 1, dtype=float)
    C = np.cos(np.outer(theta, n))
    S = np.sin(np.outer(theta, n))
    F = C @ h
    Fp = -(S @ (n * h))
    Fpp = -(C @ (n * n * h))
    Lp = Fp / F
    Q = Fpp / F - Lp * Lp - Lp * np.cos(theta) / np.sin(theta)
    return Q, Q / np.sin(theta) ** 2

def thgrid(M=300, extra=(2e-3, 1e-2, 0.05, 0.2)):
    th = np.pi * (np.arange(M) + 1.0) / (M + 1.0)
    return np.sort(np.concatenate([np.array(extra), th, np.pi - np.array(extra)]))

TH = thgrid(300)

def GL(N):
    return np.polynomial.legendre.leggauss(N)

def Q_quad(Gfun, beta, theta, breaks, nq=40):
    x, w = GL(nq)
    I0 = float(mp.besseli(0, mp.mpf(beta)))
    c = np.cos(theta)[:, None]; s = np.sin(theta)[:, None]
    M = len(theta)
    F = np.zeros(M); Fp = np.zeros(M); Fpp = np.zeros(M)
    br = sorted(set([float(b) for b in breaks]))
    for a, b in zip(br[:-1], br[1:]):
        if b - a < 1e-14:
            continue
        psi = 0.5 * (b - a) * x + 0.5 * (a + b)
        wt = 0.5 * (b - a) * w
        C = np.cos(psi)[None, :]; S = np.sin(psi)[None, :]
        Gv = Gfun(np.cos(psi))[None, :]
        eA = np.exp(beta * c * C); ch = np.cosh(beta * s * S); sh = np.sinh(beta * s * S)
        K = eA * ch
        Kt = eA * (-beta * s * C * ch + beta * c * S * sh)
        Ktt = (eA * ch * (beta ** 2 * s ** 2 * C ** 2 + beta ** 2 * c ** 2 * S ** 2 - beta * c * C)
               + eA * sh * (-2 * beta ** 2 * s * c * C * S - beta * s * S))
        fac = 1.0 / (np.pi * I0)
        F += fac * ((K * Gv) @ wt)
        Fp += fac * ((Kt * Gv) @ wt)
        Fpp += fac * ((Ktt * Gv) @ wt)
    Lp = Fp / F
    Q = Fpp / F - Lp * Lp - Lp * np.cos(theta) / np.sin(theta)
    return Q, Q / np.sin(theta) ** 2

def poly_G(cs, ds):
    def fval(u):
        v = np.ones_like(u, dtype=float)
        for c, d in zip(cs, ds):
            v = v * (c + d * u)
        return v
    return fval, []

def exp_G(alphas, ts, gam, delta):
    def fval(u):
        v = 0.5 * gam * u * u + delta * u
        for a, t in zip(alphas, ts):
            v = v + a * np.abs(u - t)
        return np.exp(-v)
    br = [0.0] + sorted([np.arccos(t) for t in ts if -1 < t < 1]) + [np.pi]
    return fval, br

def maxQd_series(cs, ds, beta):
    g = cheb_coeffs(poly_G(cs, ds)[0], len(ds))
    lam = bessel_ratios(beta, ntop_for(beta, len(ds)))
    Q, Qd = Q_of_series(g, lam, TH)
    return float(np.max(Qd)), Q, Qd

# =============================================================== (a) table
print("\n=== (a) max_u (log(G*rho_beta))''(u), criterion <= 0 ===")
betas = [0.1, 1.0, 2.3, 10.0, 50.0]
rows = [
    ("1+0.9u",                       [1.0], [0.9]),
    ("1-0.9u",                       [1.0], [-0.9]),
    ("0.5+0.5u",                     [0.5], [0.5]),
    ("0.05+0.95u",                   [0.05], [0.95]),
    ("(1+0.9u)(1-0.9u)",             [1.0, 1.0], [0.9, -0.9]),
    ("(1+0.5u)^2",                   [1.0, 1.0], [0.5, 0.5]),
    ("(1+0.9u)(1-0.3u)",             [1.0, 1.0], [0.9, -0.3]),
    ("(1+0.9u)(1-0.9u)(1+0.3u)",     [1.0, 1.0, 1.0], [0.9, -0.9, 0.3]),
    ("(1+0.6u)^3",                   [1.0, 1.0, 1.0], [0.6, 0.6, 0.6]),
    ("(1+0.9u)^2(1-0.9u)^2",         [1.0, 1.0, 1.0, 1.0], [0.9, 0.9, -0.9, -0.9]),
    ("(1+0.9u)(1-0.9u)(1+0.5u)(1-0.5u)", [1.0, 1.0, 1.0, 1.0], [0.9, -0.9, 0.5, -0.5]),
    ("(1+0.8u)^4",                   [1.0, 1.0, 1.0, 1.0], [0.8, 0.8, 0.8, 0.8]),
    ("(1+0.95u)^2(1-0.95u)^2",       [1.0, 1.0, 1.0, 1.0], [0.95, 0.95, -0.95, -0.95]),
]
print("   %-38s %s" % ("G(u)", "  ".join("b=%-7g" % b for b in betas)))
gmax = -1e9
for name, cs, ds in rows:
    vals = []
    for beta in betas:
        mx, _, _ = maxQd_series(cs, ds, beta)
        vals.append(mx); gmax = max(gmax, mx)
    print("   %-38s %s" % (name, "  ".join("%+.3e" % v for v in vals)))
print("   GLOBAL MAX over table = %.6e   (all must be <= 0)" % gmax)

# extreme / other betas, extra
print("\n   extra betas for 3 shapes:")
for name, cs, ds in [("0.05+0.95u", [0.05], [0.95]), ("(1+0.9u)^2(1-0.9u)^2",
                       [1.0, 1.0, 1.0, 1.0], [0.9, 0.9, -0.9, -0.9]),
                     ("(1+0.95u)^2(1-0.95u)^2", [1.0, 1.0, 1.0, 1.0], [0.95, 0.95, -0.95, -0.95])]:
    for beta in [0.01, 0.3, 5.0, 20.0, 100.0, 200.0]:
        mx, _, _ = maxQd_series(cs, ds, beta)
        print("     %-28s beta=%-6g  max(logH)'' = %+.4e" % (name, beta, mx))
    guard()

# =============================================================== (b) hill climb
print("\n=== (b) adversarial hill-climb (family: products of positive affine factors) ===")
rng = np.random.default_rng(7)
def obj_series(params, k, beta):
    cs = [1.0]
    ds = []
    idx = 0
    for j in range(k):
        if j > 0:
            cs.append(np.exp(params[idx])); idx += 1
        ds.append(np.tanh(params[idx]) * (cs[-1] if j == 0 else cs[-1])); idx += 1
    # fixes c_j via exp, d_j = c_j tanh  (c_1 = 1)
    mx, _, _ = maxQd_series(cs, ds, beta)
    return mx, cs, ds

for beta in [0.3, 1.0, 2.3, 5.0, 10.0, 20.0, 40.0]:
    best = -1e9; bestlab = None
    for start in range(40):
        k = int(rng.integers(2, 5))
        p = np.concatenate([rng.uniform(-2, 0.5, size=k - 1), rng.uniform(-2.5, 2.5, size=k)])
        f = obj_series(p, k, beta)[0]
        eps = 0.6
        for it in range(160):
            q = p + eps * rng.standard_normal(len(p))
            fq = obj_series(q, k, beta)[0]
            if fq > f:
                p, f = q, fq
            eps *= 0.985
        if f > best:
            best = f; bestlab = obj_series(p, k, beta)[1:]
    print("   beta=%-6g  best max(logH)'' = %+.4e   G: c=%s d=%s"
          % (beta, best, np.round(bestlab[0], 4), np.round(bestlab[1], 4)))
    guard()

print("\n=== (b2) hill-climb, general convex V (piecewise linear + quadratic) ===")
def obj_exp(params, J, beta):
    alphas = np.exp(params[:J]); ts = np.tanh(params[J:2 * J])
    gam = np.exp(params[2 * J]); delta = params[2 * J + 1]
    fval, br = exp_G(list(alphas), list(ts), gam, delta)
    Q, Qd = Q_quad(fval, beta, TH, br, nq=32)
    return float(np.max(Qd)), (alphas, ts, gam, delta)
for beta in [0.5, 2.3, 10.0, 40.0]:
    best = -1e9; bl = None
    for start in range(25):
        J = int(rng.integers(0, 3))
        p = np.concatenate([rng.uniform(-1, 2, size=J), rng.uniform(-1, 1, size=J),
                            [rng.uniform(-1, 1), rng.uniform(-8, 8)]])
        f = obj_exp(p, J, beta)[0]
        eps = 0.5
        for it in range(90):
            q = p + eps * rng.standard_normal(len(p))
            fq = obj_exp(q, J, beta)[0]
            if fq > f:
                p, f = q, fq
            eps *= 0.975
        if f > best:
            best = f; bl = obj_exp(p, J, beta)[1]
    print("   beta=%-6g  best max(logH)'' = %+.4e   V: a=%s t=%s gam=%.3g del=%.3g"
          % (beta, best, np.round(bl[0], 3), np.round(bl[1], 3), bl[2], bl[3]))
    guard()

# =============================================================== (c) sequence theorem
print("\n=== (c) does ANY log-concave multiplier sequence preserve cos-concavity? ===")
print("   (lam_0=1, lam_n = exp(-W_n), W convex; H = sum lam_n g_n T_n)")
def rand_logconcave_seq(rng, ntop=40):
    gams = np.sort(rng.uniform(0, 0.35, size=ntop)) * rng.uniform(0.1, 2.5)
    W = np.concatenate([[0.0], np.cumsum(gams)])
    return np.exp(-W)
def seq_report(name, lam, Gs):
    worst = -1e9; wl = None; nviol = 0
    for cs, ds in Gs:
        g = cheb_coeffs(poly_G(cs, ds)[0], len(ds))
        Q, Qd = Q_of_series(g, lam, TH)
        mx = float(np.max(Qd))
        if mx > 1e-9:
            nviol += 1
        if mx > worst:
            worst, wl = mx, (cs, ds)
    print("   %-26s worst max(logH)'' = %+.4e   violations=%d/%d  at c=%s d=%s"
          % (name, worst, nviol, len(Gs), np.round(wl[0], 3), np.round(wl[1], 3)))

Gset = []
for _ in range(60):
    k = int(rng.integers(1, 5))
    cs = list(10 ** rng.uniform(-1.5, 0.3, size=k))
    ds = list(np.array(cs) * np.tanh(rng.uniform(-4, 4, size=k)))
    Gset.append((cs, ds))
for rho in [0.1, 0.3, 0.6, 0.8, 0.95, 0.99]:
    lam = rho ** np.arange(0, 41)
    seq_report("Poisson rho=%.2f" % rho, lam, Gset)
for nd in [1, 2, 4, 8]:
    lam = np.exp(-(np.arange(0, 41) / nd) ** 2)
    seq_report("Gaussian exp(-n^2/%d)" % nd, lam, Gset)
for _ in range(6):
    lam = rand_logconcave_seq(rng)
    seq_report("random convex-W", lam, Gset)
    guard()

# =============================================================== (e) high precision cross-check
print("\n=== (e) mpmath dps=60 cross-check of two table entries (direct definition) ===")
def Qd_hp(fval_G, beta, u0, dps=60):
    mp.mp.dps = dps
    b = mp.mpf(beta); u = mp.mpf(u0); s = mp.sqrt(1 - u * u)
    I0 = mp.besseli(0, b)
    def H(uu):
        ss = mp.sqrt(1 - uu * uu)
        f = lambda ph: fval_G(np.array([float(uu * mp.cos(ph) + ss * mp.sin(ph))]))[0] * mp.e ** (b * mp.cos(ph))
        return mp.quad(f, [-mp.pi, 0, mp.pi]) / (2 * mp.pi * I0)
    h = mp.mpf('1e-5')
    H0 = H(u)
    Hp = (H(u + h) - H(u - h)) / (2 * h)
    Hpp = (H(u + h) - 2 * H0 + H(u - h)) / h ** 2
    mp.mp.dps = 45
    return float(Hpp / H0 - (Hp / H0) ** 2)

for (name, cs, ds), beta, u0 in [(("(1+0.9u)(1-0.9u)", [1.0, 1.0], [0.9, -0.9]), 2.3, 0.3),
                                 (("(1+0.9u)^2(1-0.9u)^2", [1., 1., 1., 1.], [.9, .9, -.9, -.9]), 10.0, 0.0)]:
    fval = poly_G(cs, ds)[0]
    hp = Qd_hp(fval, beta, u0)
    mx, _, _ = maxQd_series(cs, ds, beta)
    print("   %-24s beta=%-4g u0=%-4g : hp=%.10e ; grid max = %.6e" % (name, beta, u0, hp, mx))

print("\nDONE elapsed = %.1f s" % (time.time() - t0))
