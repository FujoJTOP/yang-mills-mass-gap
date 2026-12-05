# -*- coding: utf-8 -*-
# C2ATTACK-28 probe 3:  polynomial picture.  P_m(u) := sum_{n in Z} (I_n/I_0)^m e^{in theta}, u=cos theta
#   (A) is log P_m concave on (-1,1)?   L(u)=P'/P decreasing?
#   (B) is Q(x)=P_m(x)P_m(-x) decreasing on (0,1)?  (== score inequality (ii))
#   (C) is f_m(u) = P_m(u)/sqrt(1-u^2) log-concave?
import time
import mpmath as mp

mp.mp.dps = 40
t0 = time.time()


def guard():
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)


print("EST PEAK: < 50 MB (scalars only)")
N = 120


def Pu(beta, m, u):
    """P_m(u) = sum_{n in Z} (I_n/I_0)^m e^{i n theta}, theta=arccos u ; returns real value"""
    th = mp.acos(u)
    b = mp.mpf(beta)
    I0 = mp.besseli(0, b)
    tot = mp.mpf(0)
    for n in range(-N, N + 1):
        c = (mp.besseli(abs(n), b) / I0) ** m
        tot += c * mp.cos(n * th)
    return tot


betas = [0.1, 0.5, 1.0, 2.3, 5.0, 10.0, 20.0, 50.0]
print("=== (A) L(u)=d/du log P_m decreasing on (-1,1) ?  (max dL/du <=0) ===")
badA = 0
for beta in betas:
    for m in [1, 2, 3, 4, 9, 16]:
        guard()
        # grid in u
        us = [mp.mpf(-0.99) + mp.mpf(1.98) * i / 60 for i in range(61)]
        Ps = [Pu(beta, m, u) for u in us]
        L = []
        for i in range(1, 60):
            L.append((Ps[i + 1] - Ps[i - 1]) / (us[i + 1] - us[i - 1]) / Ps[i])
        dL = [L[i + 1] - L[i] for i in range(len(L) - 1)]
        mx = max(dL)
        if mx > mp.mpf('1e-12'):
            badA += 1
        print("beta=%-5s m=%-3d max dL/du=%.6e  logconcave=%s" %
              (beta, m, float(mx), mx <= 0))
print("(A) failures:", badA)

print("=== (B) Q(x)=P_m(x)P_m(-x) decreasing on (0,1) ? ===")
badB = 0
for beta in betas:
    for m in [1, 2, 3, 4, 9, 16]:
        guard()
        xs = [mp.mpf(0.01) + mp.mpf(0.98) * i / 40 for i in range(41)]
        Q = [Pu(beta, m, x) * Pu(beta, m, -x) for x in xs]
        dQ = [Q[i + 1] - Q[i] for i in range(len(Q) - 1)]
        mx = max(dQ)
        if mx > mp.mpf('1e-30'):
            badB += 1
            print("B-FAIL beta=%s m=%d max dQ=%.3e" % (beta, m, float(mx)))
print("(B) failures:", badB)
print("elapsed %.1fs" % (time.time() - t0))
