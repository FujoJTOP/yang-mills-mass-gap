# Newton coefficient criterion for G_m(z) = P_m(2z-1):
#   need  a_k^2 >= a_{k-1} a_{k+1} (1 + 1/k)   i.e.  r_k / r_{k+1} >= 1 + 1/k,  r_k = a_k/a_{k-1}
# If it holds for all k>=1 then sum a_k z^k has all zeros real negative (LP)  => h_m<0, h_m'>0, h_m''<0.
import time
t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD at %.0fs" % (time.time() - t0)); raise SystemExit(3)
peak_bytes = 300 * 300 * 8
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.2e GB" % (peak_bytes / 1e9))

import mpmath as mp
mp.mp.dps = 60

def pmul(a, b):
    r = [mp.mpf(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            r[i + j] += x * y
    return r

def pscale(a, s):
    return [x * s for x in a]

def padd(a, b):
    n = max(len(a), len(b)); r = [mp.mpf(0)] * n
    for i, x in enumerate(a): r[i] += x
    for i, y in enumerate(b): r[i] += y
    return r

def T_poly(n):
    u = [mp.mpf(-1), mp.mpf(2)]
    if n == 0: return [mp.mpf(1)]
    if n == 1: return u[:]
    a, b = [mp.mpf(1)], u[:]
    for k in range(2, n + 1):
        c = padd(pscale(pmul(b, u), 2), pscale(a, -1)); a, b = b, c; guard()
    return b

def coefs(m, beta, N=90, K=34):
    c0 = mp.besseli(0, beta); tot = [mp.mpf(0)] * (K + 1)
    for n in range(0, N + 1):
        cn = mp.besseli(n, beta) / c0
        w = cn ** m * (1 if n == 0 else 2)
        T = T_poly(n)[:K + 1]
        for i, x in enumerate(T): tot[i] += w * x
        guard()
    return tot

print("Newton margin  nu_k = r_k/(r_{k+1}(1+1/k)) - 1 ;  need min_k nu_k > 0")
print("%-4s %-7s %-14s %-6s %-12s" % ("m", "beta", "min nu_k", "argmin", "max nu_k"))
allpos = True
for m in [2, 3, 4, 5, 6]:
    for beta in [mp.mpf('0.1'), mp.mpf('1'), mp.mpf('2.3'), mp.mpf('10'), mp.mpf('50')]:
        a = coefs(m, beta)
        nu = []
        for k in range(1, 30):
            r_k = a[k] / a[k - 1]; r_k1 = a[k + 1] / a[k]
            nu.append((r_k / (r_k1 * (1 + mp.mpf(1) / k))) - 1)
        mn = min(nu); mx = max(nu); arg = nu.index(mn) + 1
        if mn <= 0: allpos = False
        print("%-4d %-7s %-14s %-6d %-12s" % (m, mp.nstr(beta, 4), mp.nstr(mn, 8), arg, mp.nstr(mx, 8)))
        guard()
print()
print("ALL POSITIVE:", allpos)
print("Elapsed %.1fs" % (time.time() - t0))
