# -*- coding: utf-8 -*-
"""
C2ATTACK-34 probe 4:  (i) Poisson-kernel break witness (kills the "sequence-level" route)
(ii) vM quadratic margins  (iii) 3-term-recurrence view of r_n
"""
import time
t0 = time.time()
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
    I = [mp.mpf(0)] * (ntop + 2)
    I[ntop] = mp.mpf(1)
    for n in range(ntop, 0, -1):
        I[n - 1] = I[n + 1] + (2 * n / b) * I[n]
    I0 = I[0]
    arr = np.array([float(I[n] / I0) for n in range(ntop + 1)])
    _RAT[key] = arr
    return arr

def cheb_coeffs(fval, deg, N=None):
    N = max(N or 0, deg + 12, 64)
    j = np.arange(N); th = np.pi * (j + 0.5) / N
    val = fval(np.cos(th))
    g = np.empty(deg + 1)
    for n in range(deg + 1):
        g[n] = (2.0 / N) * np.dot(val, np.cos(n * th))
    g[0] *= 0.5
    return g

def Qd_of_series(g, lam, theta):
    ntop = len(g) - 1
    h = g * lam[: ntop + 1]
    n = np.arange(ntop + 1, dtype=float)
    C = np.cos(np.outer(theta, n)); S = np.sin(np.outer(theta, n))
    F = C @ h; Fp = -(S @ (n * h)); Fpp = -(C @ (n * n * h))
    Lp = Fp / F
    Q = Fpp / F - Lp * Lp - Lp * np.cos(theta) / np.sin(theta)
    return Q, Q / np.sin(theta) ** 2

TH = np.sort(np.concatenate([np.array([2e-3, 1e-2, 0.05, 0.2, 0.4]),
                             np.pi * (np.arange(400) + 1.0) / 401.0,
                             np.pi - np.array([0.4, 0.2, 0.05, 1e-2, 2e-3])]))

print("\n=== (i) Poisson kernel lambda_n = rho^n, G=(1+a u)^2 : exact quadratic criterion ===")
print("   H = A + B u + C u^2 with A=c1c2+d1d2(1-lam2)/2, B=(c1d2+c2d1)lam1, C=d1d2 lam2")
def quad_ABC(c1, d1, c2, d2, lam1, lam2):
    A = c1 * c2 + 0.5 * d1 * d2 * (1 - lam2)
    B = (c1 * d2 + c2 * d1) * lam1
    C = d1 * d2 * lam2
    return A, B, C
def f_quad(A, B, C, u):
    return 2 * C * C * u * u + 2 * B * C * u + B * B - 2 * A * C
for rho in [0.3, 0.4, 0.6, 0.8]:
    for a in [0.5, 0.9, 0.99]:
        A, B, C = quad_ABC(1, a, 1, a, rho, rho ** 2)
        us = np.linspace(-1, 1, 4001)
        f = f_quad(A, B, C, us)
        j = int(np.argmin(f))
        # full series check
        g = cheb_coeffs(lambda u: (1 + a * u) ** 2, 2)
        Q, Qd = Qd_of_series(g, rho ** np.arange(0, 8), TH)
        print("   rho=%.2f a=%.2f : A=%.5f B=%.5f C=%.5f | min f=%+.3e at u=%+.4f | "
              "f(-1)=%+.3e | series max(logH)''=%+.4e (u=%+.4f)"
              % (rho, a, A, B, C, f[j], us[j], f_quad(A, B, C, -1.0), Qd.max(), np.cos(TH[int(np.argmax(Qd))])))

print("\n=== (i') same G, vM kernel ===")
for beta in [0.3, 1.0, 2.3, 10.0]:
    R = bessel_ratios(beta, int(3 * beta) + 100)
    for a in [0.5, 0.9, 0.99, 1.0]:
        A, B, C = quad_ABC(1, a, 1, a, R[1], R[2])
        us = np.linspace(-1, 1, 4001)
        f = f_quad(A, B, C, us)
        j = int(np.argmin(f))
        g = cheb_coeffs(lambda u: (1 + a * u) ** 2, 2)
        Q, Qd = Qd_of_series(g, R, TH)
        print("   beta=%-5g a=%.2f : r1=%.6f r2=%.6f | min f=%+.4e at u=%+.4f | "
              "series max=%+.4e" % (beta, a, R[1], R[2], f[j], us[j], Qd.max()))

print("\n=== (ii) margin landscape: G=(1+a u)^2, over (a,beta) ===")
a_grid = [0.2, 0.4, 0.6, 0.8, 0.9, 0.95, 0.99, 1.0]
b_grid = [0.05, 0.2, 0.5, 1.0, 2.3, 5.0, 10.0, 30.0, 100.0]
print("   %-8s %s" % ("a\\beta", " ".join("%9g" % b for b in b_grid)))
for a in a_grid:
    row = []
    for beta in b_grid:
        R = bessel_ratios(beta, int(3 * beta) + 100)
        g = cheb_coeffs(lambda u: (1 + a * u) ** 2, 2)
        Q, Qd = Qd_of_series(g, R, TH)
        row.append(Qd.max())
    print("   %-8.2f %s" % (a, " ".join("%+9.3e" % v for v in row)))

print("\n=== (iii) r_n's 3-term recurrence (structure that keeps K alive) ===")
print("   I_{n+1} = I_{n-1} - (2n/z) I_n   =>   r_{n+1} = r_{n-1} - (2n/z) r_n")
print("   Poisson lambda_n = rho^n: linear recurrence (ratio constant); vM: coefficient 2n/z grows.")
for beta in [0.5, 5.0]:
    R = bessel_ratios(beta, 30)
    lhs = np.array([R[n + 1] + (2 * n / beta) * R[n] - R[n - 1] for n in range(1, 30)])
    print("   beta=%-4g max|r_{n+1}+(2n/b)r_n-r_{n-1}| = %.2e  (n=1..29)" % (beta, np.max(np.abs(lhs))))

print("\nDONE %.1f s" % (time.time() - t0))
