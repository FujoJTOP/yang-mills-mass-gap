# -*- coding: utf-8 -*-
# C2ATTACK-28: fix normalization in the circle-density checks (rho_m(pi-s) vs c*rho_m(s), log-concavity of P_m)
import time
import mpmath as mp

mp.mp.dps = 40
t0 = time.time()
print("EST PEAK: < 50 MB")
N = 110


def guard():
    if time.time() - t0 > 190:
        print("TIME GUARD"); raise SystemExit(3)


def data(beta):
    b = mp.mpf(beta)
    I = [mp.besseli(n, b) for n in range(N + 1)]
    a = I[1] / I[0]          # I_1/I_0
    r = [None] + [I[n] / I[1] for n in range(1, N + 1)]
    return a, r


def P(beta, m, th):
    """P_m(th) = sum_{n in Z} (I_n/I_0)^m e^{i n th} (real)"""
    a, r = data(beta)
    tot = mp.mpf(1)
    for n in range(1, N + 1):
        tot += 2 * (r[n] * a) ** m * mp.cos(n * th)
    return tot


print("=== T4b: density lemma rho_m(pi-s) >= e^{-2 beta cos s} rho_m(s) ===")
bad = 0
for beta in [0.1, 1.0, 2.3, 10.0, 20.0, 50.0]:
    for m in [1, 2, 3, 4, 9, 16]:
        guard()
        mg = mp.inf
        for i in range(1, 20):
            s = mp.pi / 2 * i / 20
            c = mp.e ** (-2 * mp.mpf(beta) * mp.cos(s))
            v = P(beta, m, mp.pi - s) / (c * P(beta, m, s))
            if v < mg:
                mg = v
        if mg < 1:
            bad += 1
        print("beta=%-5s m=%-3d min_s ratio = %.8f  (>=1: %s)" % (beta, m, float(mg), mg >= 1))
print("T4b failures:", bad)

print("=== T5b: log-concavity of P_m in u=cos(theta) ===")
bad = 0
for beta in [0.1, 1.0, 2.3, 10.0, 20.0, 50.0]:
    for m in [1, 2, 3, 4, 9, 16]:
        guard()
        mx = -mp.inf
        h = mp.mpf('1e-8')
        for i in range(1, 30):
            th = mp.pi * i / 30
            lp = lambda t: mp.log(P(beta, m, t))
            sec = (lp(th + h) - 2 * lp(th) + lp(th - h)) / (h * h)
            fp = (lp(th + h) - lp(th - h)) / (2 * h)
            fu2 = (sec + mp.cos(th) * fp) / mp.sin(th) ** 2
            if fu2 > mx:
                mx = fu2
        if mx > 0:
            bad += 1
        print("beta=%-5s m=%-3d max_u (log P_m)'' = %.6e  concave=%s" % (beta, m, float(mx), mx <= 0))
print("T5b failures:", bad)
print("elapsed %.1fs" % (time.time() - t0))
