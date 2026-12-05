# What ARE the z-Taylor coefficients of G_m(z) = P_m(2z-1) ?
# 0F_{m-1} hypothesis is FALSE for m>=3; find the true coefficient structure.
import time, sys
t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD at %.0fs" % (time.time() - t0)); raise SystemExit(3)
peak_bytes = 200 * 200 * 8
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.2e GB" % (peak_bytes / 1e9))

import mpmath as mp
mp.mp.dps = 50

def pmul(a, b):
    r = [mp.mpf(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            r[i + j] += x * y
    return r

def pscale(a, s):
    return [x * s for x in a]

def padd(a, b):
    n = max(len(a), len(b))
    r = [mp.mpf(0)] * n
    for i, x in enumerate(a): r[i] += x
    for i, y in enumerate(b): r[i] += y
    return r

def T_poly(n):
    """T_n(2z-1) as polynomial in z, low->high."""
    u = [mp.mpf(-1), mp.mpf(2)]
    if n == 0: return [mp.mpf(1)]
    if n == 1: return u[:]
    a, b = [mp.mpf(1)], u[:]
    for k in range(2, n + 1):
        c = padd(pscale(pmul(b, u), 2), pscale(a, -1))
        a, b = b, c
        guard()
    return b

def coefs(m, beta, N=55, K=12):
    c0 = mp.besseli(0, beta)
    tot = [mp.mpf(0)] * (K + 1)
    for n in range(0, N + 1):
        cn = mp.besseli(n, beta) / c0
        w = cn ** m * (1 if n == 0 else 2)
        T = T_poly(n)[:K + 1]
        for i, x in enumerate(T): tot[i] += w * x
        guard()
    return tot

for (m, beta) in [(1, mp.mpf(1)), (2, mp.mpf(1)), (3, mp.mpf(1)), (4, mp.mpf(1)), (3, mp.mpf('2.3'))]:
    a = coefs(m, beta)
    print("=" * 78)
    print("m=%d beta=%s   a_k = [z^k] P_m(2z-1)" % (m, mp.nstr(beta, 4)))
    for k in range(11):
        r = a[k] / a[0]
        rr = (a[k] / a[k - 1]) if k > 0 else mp.mpf(0)
        print("  k=%2d  a_k/a_0 = %-26s  ratio a_k/a_{k-1} = %s" % (k, mp.nstr(r, 18), mp.nstr(rr, 18)))
    print("  predicted 0F_{m-1}(;1..1) ratios would be lam*k-ish: lam = 2^(2-m) beta^m = %s"
          % mp.nstr(mp.power(2, 2 - m) * mp.power(beta, m), 12))
print("Elapsed %.1fs" % (time.time() - t0))
