# -*- coding: utf-8 -*-
# C2ATTACK-28: corrected u-second-derivative of log P_m
#   f(th)=log P_m(cos th);  f_uu = (f'' - cot(th) f') / sin^2(th)
import time
import mpmath as mp

mp.mp.dps = 40
t0 = time.time()
print("EST PEAK: < 50 MB")
N = 110


def guard():
    if time.time() - t0 > 180:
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


print("=== T5c: log-concavity of P_m in u=cos(th)  (corrected formula) ===")
bad = 0
for beta in [0.1, 1.0, 2.3, 10.0, 20.0]:
    a, r = data(beta)
    for m in [1, 2, 3, 4, 9, 16]:
        guard()
        mx = -mp.inf
        h = mp.mpf('1e-7')
        lp = lambda t: mp.log(P(beta, m, t, a, r))
        for i in range(1, 30):
            th = mp.pi * i / 30
            sec = (lp(th + h) - 2 * lp(th) + lp(th - h)) / (h * h)
            fp = (lp(th + h) - lp(th - h)) / (2 * h)
            fu2 = (sec - mp.cos(th) / mp.sin(th) * fp) / mp.sin(th) ** 2
            if fu2 > mx:
                mx = fu2
        if mx > mp.mpf('1e-20'):
            bad += 1
        print("beta=%-5s m=%-3d max_u (log P_m)'' = %.6e  concave=%s" % (beta, m, float(mx), mx <= 0))
print("T5c failures:", bad)
print("elapsed %.1fs" % (time.time() - t0))
