# probe: does the m-fold von Mises convolution equal C_m(beta) * 0F_{m-1}(;1,...,1; 2^{2-m} beta^m z) ?
# z = (1+cos theta)/2 ;  P_m(theta) = sum_n (I_n/I_0)^m e^{i n theta}
import time, sys
t0 = time.time()
def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0)); raise SystemExit(3)

peak_bytes = 200 * 8 * 200
assert peak_bytes < 3e9, "PEAK TOO LARGE"
print("EST PEAK: %.2e GB" % (peak_bytes / 1e9))

import mpmath as mp
mp.mp.dps = 40

def c(n, beta):
    return mp.besseli(n, beta) / mp.besseli(0, beta)

def P_theta(m, beta, theta, N=90):
    s = mp.mpf(0)
    for n in range(-N, N + 1):
        s += c(abs(n), beta) ** m * mp.cos(n * theta)
        guard()
    return s

def P_z(m, beta, z):
    u = 2 * z - 1
    theta = mp.acos(u)
    return P_theta(m, beta, theta)

def F(m, lam, z, K=70):
    s = mp.mpf(0)
    for k in range(K):
        s += (lam * z) ** k / (mp.factorial(k) ** m)
        guard()
    return s

print("m beta | relative error of  P_m(2z-1)  vs  C_m * 0F_{m-1}(;1..1; lam z)")
print("        lam = 2^(2-m) * beta^m ,  C_m = P_m(theta=pi)")
worst = {}
for m in [1, 2, 3, 4, 5]:
    for beta in [mp.mpf('0.5'), mp.mpf('1'), mp.mpf('2.3'), mp.mpf('10')]:
        lam = mp.power(2, 2 - m) * mp.power(beta, m)
        C0 = P_z(m, beta, mp.mpf(0))
        errs = []
        for zs in ['0.02', '0.15', '0.35', '0.6', '0.85', '0.98']:
            z = mp.mpf(zs)
            lhs = P_z(m, beta, z)
            rhs = C0 * F(m, lam, z)
            rel = abs(lhs - rhs) / max(abs(lhs), mp.mpf('1e-300'))
            errs.append(float(rel))
        w = max(errs)
        worst[(m, float(beta))] = w
        print("  m=%d beta=%-5s lam=%-14s maxrel=%.3e   %s" % (
            m, mp.nstr(beta, 5), mp.nstr(lam, 8), w, errs))

print()
print("SUMMARY worst over all: %.3e" % max(worst.values()))
print("If maxrel ~ 1e-30 or below => closed form HYPOTHESIS CONFIRMED numerically.")
print("Elapsed %.1fs" % (time.time() - t0))
