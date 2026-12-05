# -*- coding: utf-8 -*-
# C2ATTACK-28 probe 2:  circle picture.  rho_m = von Mises^{*m} on the circle.
#   (A) verify density-ratio lemma  rho_m(pi-s) >= e^{-2 beta cos s} rho_m(s)
#   (B) verify score  K_m(t) = -rho_m'(t)/rho_m(t)  satisfies  K_m(pi-s) >= K_m(s)
#   (C) verify log-concavity of rho_m :  (log rho_m)'' <= 0 on (0,pi)
import time
import mpmath as mp

mp.mp.dps = 60
t0 = time.time()


def guard():
    if time.time() - t0 > 205:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)


print("EST PEAK: < 50 MB (scalars only)")

N = 200


def rho_and_derivs(beta, m, th):
    """rho_m(th), rho_m'(th), rho_m''(th) via Fourier series, normalized so rho is a density."""
    b = mp.mpf(beta)
    tot0 = mp.mpf(0)
    tot1 = mp.mpf(0)
    tot2 = mp.mpf(0)
    for n in range(-N, N + 1):
        I = mp.besseli(abs(n), b)
        c = (I / mp.besseli(0, b)) ** m
        e = mp.e ** (1j * n * th)
        tot0 += c * e
        tot1 += c * (1j * n) * e
        tot2 += c * (1j * n) ** 2 * e
    f = mp.re(tot0) / (2 * mp.pi)
    f1 = mp.re(tot1) / (2 * mp.pi)
    f2 = mp.re(tot2) / (2 * mp.pi)
    return f, f1, f2


betas = [0.1, 0.5, 1.0, 2.3, 5.0, 10.0, 20.0, 50.0]
print("=== (A) density ratio  rho_m(pi-s)/rho_m(s)  vs  c=e^{-2 beta cos s} ===")
badA = 0
for beta in betas:
    for m in [1, 2, 3, 4, 9, 16]:
        for s in [0.1, 0.5, 0.9, 1.2, 1.5]:
            guard()
            f1, _, _ = rho_and_derivs(beta, m, mp.pi - mp.mpf(s))
            f2, _, _ = rho_and_derivs(beta, m, mp.mpf(s))
            ratio = f1 / f2
            c = mp.e ** (-2 * mp.mpf(beta) * mp.cos(mp.mpf(s)))
            if ratio < c * (1 - mp.mpf('1e-25')):
                badA += 1
                print("A-FAIL beta=%s m=%d s=%s ratio=%.10e c=%.10e" %
                      (beta, m, s, float(ratio), float(c)))
print("(A) failures:", badA)

print("=== (B) score  K_m(pi-s) >= K_m(s) ? ===")
badB = 0
for beta in betas:
    for m in [1, 2, 3, 4, 9, 16]:
        for s in [0.1, 0.5, 0.9, 1.2, 1.5]:
            guard()
            f1, d1, _ = rho_and_derivs(beta, m, mp.pi - mp.mpf(s))
            f2, d2, _ = rho_and_derivs(beta, m, mp.mpf(s))
            K1 = -d1 / f1
            K2 = -d2 / f2
            if K1 < K2 * (1 - mp.mpf('1e-25')):
                badB += 1
                print("B-FAIL beta=%s m=%d s=%s K(pi-s)=%.10e K(s)=%.10e ratio=%.10f" %
                      (beta, m, s, float(K1), float(K2), float(K1 / K2)))
print("(B) failures:", badB)

print("=== (C) log-concavity of rho_m: max (log rho_m)'' on (0,pi) ===")
for beta in betas:
    for m in [1, 2, 3, 4, 9, 16]:
        guard()
        mx = -mp.inf
        for i in range(1, 40):
            th = mp.pi * i / 40
            f, d, dd = rho_and_derivs(beta, m, th)
            sec = dd / f - (d / f) ** 2
            if sec > mx:
                mx = sec
        print("beta=%-5s m=%-3d max(log rho)''=%.6e  log-concave=%s" %
              (beta, m, float(mx), mx <= 0))
print("elapsed %.1fs" % (time.time() - t0))
