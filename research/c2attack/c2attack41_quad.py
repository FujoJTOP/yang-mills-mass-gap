# -*- coding: utf-8 -*-
# C2ATTACK-41 supplementary: direct quadrature of nu_n variance vs (log Z_n)''
# EST PEAK: < 0.05 GB
import time
import mpmath as mp

t0 = time.time()
mp.mp.dps = 40

def Z(n, b):
    f = lambda t: mp.e ** (b * t) * (1 - t * t) ** (n - mp.mpf(1) / 2)
    return mp.quad(f, [-1, 1])

def pearson(n, b):
    f = lambda t: mp.e ** (b * t) * (1 - t * t) ** (n - mp.mpf(1) / 2)
    Zv = mp.quad(f, [-1, 1])
    E1 = mp.quad(lambda t: t * f(t), [-1, 1]) / Zv
    E2 = mp.quad(lambda t: t * t * f(t), [-1, 1]) / Zv
    return E2 - E1 * E1

def logI2(n, b):
    In = mp.besseli(n, b)
    Ipm = (mp.besseli(n - 1, b) + mp.besseli(n + 1, b)) / 2
    Ipp = (mp.besseli(abs(n - 2), b) + 2 * In + mp.besseli(n + 2, b)) / 4
    return Ipp / In - (Ipm / In) ** 2

def pfun(n, b):
    return mp.besseli(n - 1, b) / mp.besseli(n, b)

print("=== variance: quadrature vs (log I_n)''+n/beta^2 ===")
for (n, b) in [(1, mp.mpf('1')), (2, mp.mpf('1')), (1, mp.mpf('2.3')),
               (3, mp.mpf('10')), (5, mp.mpf('0.5')), (1, mp.mpf('20'))]:
    vq = pearson(n, b)
    vf = logI2(n, b) + n / b ** 2
    print("n=%d beta=%s  quad=%s  formula=%s  rel.diff=%s" %
          (n, b, mp.nstr(vq, 15), mp.nstr(vf, 15), mp.nstr(abs(vq - vf) / vq, 4)))

print("=== p_n: quadrature representation (2/b)(n-1/2)Z_{n-1}/Z_n vs besseli ===")
for (n, b) in [(1, mp.mpf('1')), (2, mp.mpf('1')), (1, mp.mpf('2.3')), (3, mp.mpf('10'))]:
    pr = (2 / b) * (n - mp.mpf(1) / 2) * Z(n - 1, b) / Z(n, b)
    pb = pfun(n, b)
    print("n=%d beta=%s  quad_rep=%s  besseli=%s  rel.diff=%s" %
          (n, b, mp.nstr(pr, 15), mp.nstr(pb, 15), mp.nstr(abs(pr - pb) / pb, 4)))

print("ELAPSED %.1f s" % (time.time() - t0))
