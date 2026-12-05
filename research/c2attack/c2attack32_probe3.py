# C2ATTACK-32 probe (C): 2-parameter / 3-step families (fixed factor-2 in Chebyshev)
import time, sys
t0 = time.time()
print("EST PEAK: < 50 MB (mpmath scalars only)")
from mpmath import mp, mpf, cos, sin, pi, log, sqrt, fsum, besseli, nstr

def guard(lim=200.0):
    if time.time() - t0 > lim:
        print("TIME GUARD: abort %.1f s" % (time.time() - t0)); sys.exit(3)

def miller_ratios(beta, N, dps):
    mp.dps = dps
    b = mpf(beta)
    Ip = [mpf(0)] * (N + 2)
    Ip[N] = mpf(1); Ip[N + 1] = mpf(0)
    for n in range(N, 0, -1):
        Ip[n - 1] = Ip[n + 1] + (2 * mpf(n) / b) * Ip[n]
    s = Ip[0]
    return [Ip[n] / s for n in range(N + 1)]

def eval_Q(theta, w, N):
    """w = coefficients of the Z-sum: h = 1 + 2*sum_{n>=1} w_n cos(n th)."""
    th = mpf(theta); c1 = cos(th); s1 = sin(th)
    cs = [mpf(0)] * (N + 1); sn = [mpf(0)] * (N + 1)
    cs[0] = mpf(1); sn[0] = mpf(0)
    if N >= 1: cs[1] = c1; sn[1] = s1
    for n in range(1, N):
        cs[n + 1] = 2 * c1 * cs[n] - cs[n - 1]
        sn[n + 1] = 2 * c1 * sn[n] - sn[n - 1]
    g  = 1 + 2 * fsum([w[n] * cs[n] for n in range(1, N + 1)])
    g1 = -2 * fsum([w[n] * mpf(n) * sn[n] for n in range(1, N + 1)])
    g2 = -2 * fsum([w[n] * mpf(n * n) * cs[n] for n in range(1, N + 1)])
    L1 = g1 / g; L2 = g2 / g - L1 * L1
    return L2 - L1 * (c1 / s1)

def maxQ(w, N, ntheta=61, dps=40):
    mp.dps = dps
    worst = mpf(-1e9); arg = None
    for j in range(ntheta):
        th = pi * (mpf(j) + mpf('0.5')) / ntheta
        Q = eval_Q(th, w, N)
        if Q > worst: worst, arg = Q, th
    return worst, arg

# cross-validation: rho_3 via w=r^3 == rho_2*rho  (both at beta=2.3)
mp.dps = 40
beta = mpf('2.3'); N = 120
r = miller_ratios(beta, N, 40)
w3 = [mpf(0)] + [r[n] ** 3 for n in range(1, N + 1)]
print("[cv] rho_3, beta=2.3 : max Q =", nstr(maxQ(w3, N)[0], 6), " at th=", nstr(maxQ(w3, N)[1], 6))

# 3-step with two parameters: rho_2^{(bp)} * rho^{(b)}
print("\n[a] H = rho_2^{(bp)} * rho^{(b)}   (should be cos-concave if general claim holds)")
print("    bp      b     max Q          at th")
for bp in [mpf('0.2'), mpf('0.5'), mpf('2.3'), mpf(5), mpf(10), mpf(30)]:
    for b in [mpf('0.2'), mpf('0.5'), mpf('2.3'), mpf(5), mpf(10), mpf(30)]:
        mp.dps = 45
        M = max(bp, b)
        N = int(M) + int(4 * sqrt(M)) + 90
        rp = miller_ratios(bp, N, 45)
        rb = miller_ratios(b, N, 45)
        w = [mpf(0)] + [rp[k] ** 2 * rb[k] for k in range(1, N + 1)]
        worst, arg = maxQ(w, N, 61, 45)
        print("    %-6s %-5s %-14s %-9s  %s"
              % (bp, b, nstr(worst, 5), nstr(arg, 5), "ok" if worst < 0 else "*** FAIL ***"))
    guard()

print("\n[b] H = rho_3^{(bp)} * rho^{(b)}")
for bp in [mpf('0.5'), mpf('2.3'), mpf(10)]:
    for b in [mpf('0.5'), mpf('2.3'), mpf(10)]:
        mp.dps = 45
        M = max(bp, b)
        N = int(M) + int(4 * sqrt(M)) + 90
        rp = miller_ratios(bp, N, 45)
        rb = miller_ratios(b, N, 45)
        w = [mpf(0)] + [rp[k] ** 3 * rb[k] for k in range(1, N + 1)]
        worst, arg = maxQ(w, N, 61, 45)
        print("    bp=%-5s b=%-5s max Q=%-14s at th=%-9s %s"
              % (bp, b, nstr(worst, 5), nstr(arg, 5), "ok" if worst < 0 else "*** FAIL ***"))
    guard()

print("\n[c] H = rho_2^{(bp)} * rho_2^{(b)}")
for bp in [mpf('0.5'), mpf('2.3'), mpf(10)]:
    for b in [mpf('0.5'), mpf('2.3'), mpf(10)]:
        mp.dps = 45
        M = max(bp, b)
        N = int(M) + int(4 * sqrt(M)) + 90
        rp = miller_ratios(bp, N, 45)
        rb = miller_ratios(b, N, 45)
        w = [mpf(0)] + [rp[k] ** 2 * rb[k] ** 2 for k in range(1, N + 1)]
        worst, arg = maxQ(w, N, 61, 45)
        print("    bp=%-5s b=%-5s max Q=%-14s at th=%-9s %s"
              % (bp, b, nstr(worst, 5), nstr(arg, 5), "ok" if worst < 0 else "*** FAIL ***"))
    guard()

print("\n[d] asymmetric 4-step: rho_2^{(b1)}*rho_2^{(b2)} with b1 << b2")
for b1, b2 in [(mpf('0.2'), mpf(20)), (mpf(20), mpf('0.2')), (mpf(1), mpf(30)), (mpf(30), mpf(1))]:
    mp.dps = 45
    N = int(max(b1, b2)) + int(4 * sqrt(max(b1, b2))) + 90
    r1 = miller_ratios(b1, N, 45)
    r2 = miller_ratios(b2, N, 45)
    w = [mpf(0)] + [r1[k] ** 2 * r2[k] ** 2 for k in range(1, N + 1)]
    worst, arg = maxQ(w, N, 61, 45)
    print("    b1=%-5s b2=%-5s max Q=%-14s at th=%-9s %s"
          % (b1, b2, nstr(worst, 5), nstr(arg, 5), "ok" if worst < 0 else "*** FAIL ***"))
    guard()
print("\nDONE %.1f s" % (time.time() - t0))
