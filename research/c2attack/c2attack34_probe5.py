# -*- coding: utf-8 -*-
"""C2ATTACK-34 probe 5: final table with validity check (G>0 on [-1,1] enforced)."""
import time, numpy as np, mpmath as mp
t0 = time.time()
mp.mp.dps = 40
print("EST PEAK: %.3f GB" % ((4096 * 4096 * 8) / 1e9))
_RAT = {}
def bessel_ratios(beta, ntop):
    key = (round(float(beta), 12), int(ntop))
    if key in _RAT: return _RAT[key]
    b = mp.mpf(beta); I = [mp.mpf(0)] * (ntop + 2); I[ntop] = mp.mpf(1)
    for n in range(ntop, 0, -1):
        I[n - 1] = I[n + 1] + (2 * n / b) * I[n]
    arr = np.array([float(I[n] / I[0]) for n in range(ntop + 1)])
    _RAT[key] = arr; return arr
def ntop_for(beta, nd): return max(int(nd), int(3.0 * beta) + 100)
def cheb_coeffs(fval, deg, N=None):
    N = max(N or 0, deg + 12, 64); j = np.arange(N); th = np.pi * (j + 0.5) / N
    val = fval(np.cos(th)); g = np.empty(deg + 1)
    for n in range(deg + 1):
        g[n] = (2.0 / N) * np.dot(val, np.cos(n * th))
    g[0] *= 0.5; return g
def Qd(g, lam, theta):
    ntop = len(g) - 1; h = g * lam[:ntop + 1]; n = np.arange(ntop + 1, dtype=float)
    C = np.cos(np.outer(theta, n)); S = np.sin(np.outer(theta, n))
    F = C @ h; Fp = -(S @ (n * h)); Fpp = -(C @ (n * n * h))
    Lp = Fp / F
    Q = Fpp / F - Lp * Lp - Lp * np.cos(theta) / np.sin(theta)
    return Q, Q / np.sin(theta) ** 2
TH = np.sort(np.concatenate([np.array([2e-3, 1e-2, 0.05, 0.2, 0.4, 0.8]),
                             np.pi * (np.arange(300) + 1.0) / 301.0,
                             np.pi - np.array([0.8, 0.4, 0.2, 0.05, 1e-2, 2e-3])]))
def polyf(cs, ds):
    def f(u):
        v = np.ones_like(u, dtype=float)
        for c, d in zip(cs, ds): v = v * (c + d * u)
        return v
    return f
rows = [
    ("1+0.9u",                     [1.0], [0.9]),
    ("1-0.9u",                     [1.0], [-0.9]),
    ("0.5+0.5u",                   [0.5], [0.5]),
    ("0.06+0.05u",                 [0.06], [0.05]),
    ("(1+0.9u)(1-0.9u)",           [1.0, 1.0], [0.9, -0.9]),
    ("(1+0.5u)^2",                 [1.0, 1.0], [0.5, 0.5]),
    ("(1+0.9u)(1-0.3u)",           [1.0, 1.0], [0.9, -0.3]),
    ("(0.6+0.4u)(0.7+0.69u)",      [0.6, 0.7], [0.4, 0.69]),
    ("(1+0.9u)(1-0.9u)(1+0.3u)",   [1.0, 1.0, 1.0], [0.9, -0.9, 0.3]),
    ("(1+0.6u)^3",                 [1.0, 1.0, 1.0], [0.6, 0.6, 0.6]),
    ("(0.5+0.3u)(0.6+0.5u)(0.7-0.6u)", [0.5, 0.6, 0.7], [0.3, 0.5, -0.6]),
    ("(1+0.9u)^2(1-0.9u)^2",       [1.0]*4, [0.9, 0.9, -0.9, -0.9]),
    ("(1+0.9u)(1-0.9u)(1+0.5u)(1-0.5u)", [1.0]*4, [0.9, -0.9, 0.5, -0.5]),
    ("(1+0.8u)^4",                 [1.0]*4, [0.8]*4),
    ("(1+0.95u)^2(1-0.95u)^2",     [1.0]*4, [0.95, 0.95, -0.95, -0.95]),
    ("(0.51+0.5u)(0.52+0.51u)(0.53-0.52u)(0.55+0.54u)", [0.51, 0.52, 0.53, 0.55], [0.5, 0.51, -0.52, 0.54]),
]
betas = [0.1, 1.0, 2.3, 10.0, 50.0]
print("\n=== FINAL TABLE:  max_u (log(G*rho_beta))''(u)   [criterion <= 0] ===")
print("   validity: min G on [-1,1] must be > 0")
print("   %-52s %s" % ("G(u)", " ".join("b=%-7g" % b for b in betas)))
uu = np.linspace(-1, 1, 20001)
gmax = -1e9
for name, cs, ds in rows:
    f = polyf(cs, ds)
    mn = float(np.min(f(uu)))
    vals = []
    for beta in betas:
        g = cheb_coeffs(f, len(ds))
        _, QD = Qd(g, bessel_ratios(beta, ntop_for(beta, len(ds))), TH)
        vals.append(QD.max()); gmax = max(gmax, QD.max())
    flag = "" if mn > 0 else "  <-- INVALID (G<=0)"
    print("   %-52s %s   minG=%.3g%s" % (name, " ".join("%+.3e" % v for v in vals), mn, flag))
print("   GLOBAL MAX = %.6e" % gmax)
print("\nDONE %.1f s" % (time.time() - t0))
