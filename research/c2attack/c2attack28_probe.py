# -*- coding: utf-8 -*-
# C2ATTACK-28 probe: structure of R_m(s)=F_m(pi-s)/F_m(s), F_m=sum n r_n^m sin(n t)
# Questions:
#  Q1: is R_m(s) increasing in m?  (== the double sum >=0)
#  Q2: is h_m(t)=F_m(t)/F_1(t) increasing in t on (0,pi)?  (sufficient)
#  Q3: does Q1 survive for generic convex mu (r_n=exp(-mu_n)) ?
import time
import mpmath as mp

mp.mp.dps = 50
t0 = time.time()


def guard():
    if time.time() - t0 > 205:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)


print("EST PEAK: < 50 MB  (scalars only)")

N = 150


def bessel_r(beta):
    b = mp.mpf(beta)
    I = [mp.besseli(n, b) for n in range(N + 1)]
    r = [mp.mpf(0)] * (N + 1)
    for n in range(1, N + 1):
        r[n] = I[n] / I[1]
    return r


def Fm(r, m, th):
    tot = mp.mpf(0)
    for n in range(1, N + 1):
        rn = r[n]
        if rn == 0:
            continue
        tot += n * (rn ** m) * mp.sin(n * th)
    return tot


betas = [0.1, 0.5, 1.0, 2.3, 5.0, 10.0, 20.0, 50.0]
ss = [0.1, 0.3, 0.5, 0.7, 1.0, 1.2, 1.4, 1.55]
ms = [1, 2, 3, 4, 6, 9, 16, 25, 36, 60]

print("=== Q1: R_m increasing in m ?  (mono=all steps up, ge=all >=R_1) ===")
bad1 = 0
for beta in betas:
    r = bessel_r(beta)
    for s in ss:
        th = mp.mpf(s)
        vals = []
        for m in ms:
            guard()
            vals.append(Fm(r, m, mp.pi - th) / Fm(r, m, th))
        mono = all(vals[i + 1] >= vals[i] for i in range(len(vals) - 1))
        ge = all(v >= vals[0] for v in vals)
        if not (mono and ge):
            bad1 += 1
        print("beta=%-5s s=%-5s mono=%-5s ge=%-5s R1=%.6e R_last=%.6e" %
              (beta, s, mono, ge, float(vals[0]), float(vals[-1])))
print("Q1 failures:", bad1)

print("=== Q2: h_m(t)=F_m(t)/F_1(t) increasing in t ? ===")
thgrid = [mp.mpf(0.02) + (mp.pi - mp.mpf(0.04)) * i / 39 for i in range(40)]
bad2 = 0
for beta in [0.1, 1.0, 2.3, 10.0, 50.0]:
    r = bessel_r(beta)
    F1 = [Fm(r, 1, th) for th in thgrid]
    for m in [2, 4, 9, 16, 36]:
        guard()
        hv = [Fm(r, m, th) / F1[i] for i, th in enumerate(thgrid)]
        mono = all(hv[i + 1] >= hv[i] for i in range(len(hv) - 1))
        if not mono:
            bad2 += 1
        print("beta=%-5s m=%-3d h_mono=%-5s h(0+)=%.5f h(pi-)=%.5f" %
              (beta, m, mono, float(hv[0]), float(hv[-1])))
print("Q2 failures:", bad2)

print("=== Q3: generic convex mu: r_n=exp(-mu_n), mu_n=c*n^p ===")
for p in [1.0, 1.5, 2.0]:
    for c in [0.05, 0.2, 0.5]:
        r = [mp.mpf(0)] * (N + 1)
        for n in range(1, N + 1):
            r[n] = mp.e ** (-mp.mpf(c) * mp.mpf(n) ** p)
        for s in [0.3, 0.7, 1.2]:
            th = mp.mpf(s)
            vals = []
            for m in ms:
                guard()
                vals.append(Fm(r, m, mp.pi - th) / Fm(r, m, th))
            mono = all(vals[i + 1] >= vals[i] for i in range(len(vals) - 1))
            ge = all(v >= vals[0] for v in vals)
            print("p=%.1f c=%.2f s=%.1f mono=%-5s ge=%-5s R1=%.6e Rlast=%.6e" %
                  (p, c, s, mono, ge, float(vals[0]), float(vals[-1])))
print("elapsed %.1fs" % (time.time() - t0))
