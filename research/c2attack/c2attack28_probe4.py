# -*- coding: utf-8 -*-
# C2ATTACK-28: extra probe -- is the DENSITY ratio D_m = rho_m(pi-s)/rho_m(s) increasing in m?
# and is the L-ratio L(-x)/L(x) monotone?
import time
import mpmath as mp

mp.mp.dps = 40
t0 = time.time()
print("EST PEAK: < 50 MB")
N = 100


def guard():
    if time.time() - t0 > 170:
        print("TIME GUARD"); raise SystemExit(3)


def data(beta):
    b = mp.mpf(beta)
    I = [mp.besseli(n, b) for n in range(N + 1)]
    return I[1] / I[0], [None] + [I[n] / I[1] for n in range(1, N + 1)]


def P(beta, m, th, a, r):
    tot = mp.mpf(1)
    for n in range(1, N + 1):
        tot += 2 * (r[n] * a) ** m * mp.cos(n * th)
    return tot


print("=== D_m = rho_m(pi-s)/rho_m(s) increasing in m ?  min over m of D_{m+1}-D_m ===")
for beta in [0.1, 1.0, 2.3, 10.0, 20.0]:
    a, r = data(beta)
    for s in [0.2, 0.5, 0.9, 1.2]:
        guard()
        th = mp.mpf(s)
        Ds = [P(beta, m, mp.pi - th, a, r) / P(beta, m, th, a, r) for m in [1, 2, 3, 4, 6, 9, 16, 36]]
        dif = [Ds[i + 1] - Ds[i] for i in range(len(Ds) - 1)]
        print("beta=%-5s s=%-4s D_1=%.6e D_inf=%.6e  mono=%s  min_dif=%.3e" %
              (beta, s, float(Ds[0]), float(Ds[-1]),
               all(d >= -mp.mpf('1e-30') for d in dif), float(min(dif))))

print("=== L-ratio = P_m'(-x)/P_m'(x) / (P_m(-x)/P_m(x)) = [L(-x)/L(x)]  (should be >=1) ===")
for beta in [0.1, 1.0, 2.3]:
    a, r = data(beta)
    for s in [0.3, 0.8, 1.2]:
        guard()
        x = mp.cos(mp.mpf(s))
        h = mp.mpf('1e-8')
        out = []
        for m in [1, 2, 3, 4, 9, 16]:
            # L(u) = d/du log P ; use theta derivative
            def lp(t, m=m):
                return mp.log(P(beta, m, t, a, r))
            # d/du at u=x and u=-x  (u=cos th)
            th = mp.acos(x)
            dL = lambda t: (lp(t + h) - lp(t - h)) / (2 * h) / (-mp.sin(t))
            Lp = dL(th)
            Lm = dL(mp.pi - th)
            out.append(float(Lm / Lp))
        print("beta=%-5s s=%-4s L(-x)/L(x) over m=1,2,3,4,9,16: %s" %
              (beta, s, " ".join("%.4f" % v for v in out)))
print("elapsed %.1fs" % (time.time() - t0))
