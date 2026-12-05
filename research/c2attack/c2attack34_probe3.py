# -*- coding: utf-8 -*-
"""
C2ATTACK-34 probe 3.

(1) settle the "sequence theorem" test with WELL-CONDITIONED G (|d_j| <= 0.8 c_j, so
    G stays bounded away from 0): Poisson / Gaussian / random log-concave multipliers.
(2) vM kernel on the same well-conditioned G (sanity).
(3) quadratic case: exact action of T_beta on 1,u,u^2 ; check the [T] criterion
    f(u) = 2C^2u^2+2BCu+B^2-2AC >= 0 on [-1,1] for d1*d2 <= 0, and test d1*d2 > 0.
(4) vM with G vanishing at an endpoint (endpoint-artifact stress test).
"""
import time
t0 = time.time()
def guard(lim=200.0):
    if time.time() - t0 > lim:
        print("TIME GUARD abort %ds" % (time.time() - t0)); raise SystemExit(3)

import numpy as np
import mpmath as mp
mp.mp.dps = 40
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
    ntop = len(g) - 1
    h = g * lam[: ntop + 1]
    n = np.arange(ntop + 1, dtype=float)
    C = np.cos(np.outer(theta, n)); S = np.sin(np.outer(theta, n))
    F = C @ h
    Fp = -(S @ (n * h))
    Fpp = -(C @ (n * n * h))
    Lp = Fp / F
    Q = Fpp / F - Lp * Lp - Lp * np.cos(theta) / np.sin(theta)
    return Q, Q / np.sin(theta) ** 2

THall = np.sort(np.concatenate([np.array([2e-3, 1e-2, 0.05, 0.2]),
                                np.pi * (np.arange(300) + 1.0) / 301.0,
                                np.pi - np.array([0.2, 0.05, 1e-2, 2e-3])]))
THint = THall[(THall > 0.3176) & (THall < np.pi - 0.3176)]   # |u| <= 0.95

def poly_G(cs, ds):
    def fval(u):
        v = np.ones_like(u, dtype=float)
        for c, d in zip(cs, ds):
            v = v * (c + d * u)
        return v
    return fval

rng = np.random.default_rng(20261201)

# well-conditioned family: |d_j| <= 0.8 c_j  =>  G in [0.2^k, ...]*prod c  (no endpoint zeros)
Gwc = []
for _ in range(80):
    k = int(rng.integers(1, 5))
    cs = list(10 ** rng.uniform(-0.7, 0.3, size=k))
    ds = list(np.array(cs) * rng.uniform(-0.8, 0.8, size=k))
    Gwc.append((cs, ds))
# also G bounded away from 0 AND from above with wild asymmetry
for _ in range(40):
    cs = [1.0, 10 ** rng.uniform(-0.5, 0.5)]
    ds = [0.79, -0.79 * 10 ** rng.uniform(-0.5, 0.5)]
    Gwc.append((cs, ds))

print("\n=== (1) multiplier sequences on WELL-CONDITIONED G (%d) ===" % len(Gwc))
def seq_report(name, lam):
    worst = -1e9; wl = None; wth = None; nviol = 0; nviol_int = 0
    for cs, ds in Gwc:
        g = cheb_coeffs(poly_G(cs, ds), len(ds))
        Q, Qd = Q_of_series(g, lam, THall)
        mx = float(np.max(Qd)); 
        if mx > 1e-9:
            nviol += 1
        if float(np.max(np.interp(THint, THall, Qd))) > 1e-9:
            nviol_int += 1
        if mx > worst:
            worst = mx; wl = (cs, ds); wth = THall[int(np.argmax(Qd))]
    print("   %-24s worst=%+.4e (theta=%.3f, u=%+.3f) viol=%d/%d (interior %d)"
          % (name, worst, wth, np.cos(wth), nviol, len(Gwc), nviol_int))

for rho in [0.2, 0.4, 0.6, 0.8, 0.95]:
    seq_report("Poisson rho=%.2f" % rho, rho ** np.arange(0, 41))
for nd in [1, 4, 8, 16]:
    seq_report("Gaussian exp(-n^2/%d)" % nd, np.exp(-(np.arange(0, 41) / nd) ** 2))
guard()

# vM sanity on same family
print("\n=== (2) vM kernel (r_n = I_n/I_0) on the same family ===")
for beta in [0.1, 1.0, 2.3, 10.0, 50.0]:
    lam = bessel_ratios(beta, ntop_for(beta, 40))
    seq_report("vM beta=%-5g" % beta, lam)
    guard()

# =============================================================== (3) quadratic exact
print("\n=== (3) quadratic case ===")
def quad_exact(c1, d1, c2, d2, beta):
    r = bessel_ratios(beta, max(4, int(3 * beta) + 100))
    A = c1 * c2 + 0.5 * d1 * d2 * (1 - r[2])
    B = (c1 * d2 + c2 * d1) * r[1]
    C = d1 * d2 * r[2]
    return A, B, C

print("   exact T_beta on 1,u,u^2 vs series (beta=2.3, G=(1+0.7u)(2-0.5u)):")
A, B, C = quad_exact(1.0, 0.7, 2.0, -0.5, 2.3)
g = cheb_coeffs(poly_G([1.0, 2.0], [0.7, -0.5]), 2)
lam = bessel_ratios(2.3, ntop_for(2.3, 40))
uu = np.array([-0.7, 0.0, 0.4])
Q, Qd = Q_of_series(g, lam, np.arccos(uu))
Hser = None
print("      A,B,C = %.8f %.8f %.8f" % (A, B, C))
print("      Q at u=-0.7,0,0.4 : %s" % np.round(Q, 8))
print("      (logH)'' at those  : %s" % np.round(Qd, 8))
fvals = 2 * C ** 2 * uu ** 2 + 2 * B * C * uu + B ** 2 - 2 * A * C
print("      f(u) = 2C^2u^2+2BCu+B^2-2AC -> sign(f)=%s  (must be >=0)" % np.sign(fvals))

# sweep: quadratics with d1*d2 <= 0  (must always hold)
bad = 0; worst = 1e9
uu_fine = np.linspace(-1, 1, 2001)
for beta in [0.05, 0.3, 1.0, 2.3, 10.0, 50.0, 150.0]:
    for _ in range(150):
        c1 = 10 ** rng.uniform(-1, 0.5); c2 = 10 ** rng.uniform(-1, 0.5)
        d1 = c1 * rng.uniform(-0.95, 0.95)
        d2 = -c2 * rng.uniform(-0.95, 0.95)     # d1*d2 <= 0
        A, B, C = quad_exact(c1, d1, c2, d2, beta)
        f = 2 * C ** 2 * uu_fine ** 2 + 2 * B * C * uu_fine + B ** 2 - 2 * A * C
        worst = min(worst, float(np.min(f)))
        if np.min(f) < -1e-12:
            bad += 1
    guard()
print("   d1*d2<=0 sweep: violations of f>=0 : %d ; min f = %.3e  (beta<=150)" % (bad, worst))

# sweep: d1*d2 > 0
bad2 = 0; worst2 = 1e9; wlab = None
for beta in [0.05, 0.3, 1.0, 2.3, 10.0, 50.0, 150.0]:
    for _ in range(150):
        c1 = 10 ** rng.uniform(-1, 0.5); c2 = 10 ** rng.uniform(-1, 0.5)
        d1 = c1 * rng.uniform(-0.95, 0.95)
        d2 = c2 * rng.uniform(-0.95, 0.95)      # d1*d2 > 0
        A, B, C = quad_exact(c1, d1, c2, d2, beta)
        f = 2 * C ** 2 * uu_fine ** 2 + 2 * B * C * uu_fine + B ** 2 - 2 * A * C
        mn = float(np.min(f))
        if mn < -1e-10:
            bad2 += 1
            if mn < worst2:
                worst2 = mn; wlab = (beta, c1, d1, c2, d2)
    guard()
print("   d1*d2>0  sweep: violations of f>=0 : %d ; worst min f = %.3e  %s"
      % (bad2, worst2, "" if wlab is None else "beta=%.3g c=(%.3f,%.3f) d=(%.3f,%.3f)" % wlab))

# =============================================================== (4) endpoint stress
print("\n=== (4) vM kernel with G vanishing at an endpoint (limit of the class) ===")
for k in [1, 2, 3]:
    for beta in [0.3, 2.3, 10.0]:
        cs = [1.0] * k; ds = [1.0] * k        # G=(1+u)^k, zero at u=-1
        g = cheb_coeffs(poly_G(cs, ds), k)
        lam = bessel_ratios(beta, ntop_for(beta, 40))
        Q, Qd = Q_of_series(g, lam, THall)
        j = int(np.argmax(Qd))
        print("   G=(1+u)^%d beta=%-5g : max(logH)''=%+.3e at u=%+.6f ; near-endpoint values: %s"
              % (k, beta, Qd[j], np.cos(THall[j]), np.round(Qd[:6], 6)))
    guard()

print("\nDONE %.1f s" % (time.time() - t0))
