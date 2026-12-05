# c2attack33_probe2.py -- quick diagnostic, selects m and beta from argv
# usage: probe2.py "4" "6,10,50,200"
import sys
import time
import mpmath as mp

PI = mp.pi
t0 = time.time()
print("EST PEAK: 0.0000 GB (mpmath scalars)")


def guard(tag=""):
    if time.time() - t0 > 820:
        print("TIME GUARD(%s) at %.0fs" % (tag, time.time() - t0))
        raise SystemExit(3)


def Bf(t, m):
    c = mp.cos(t / m)
    s = mp.sin(t / m)
    return (mp.mpf(m - 1) * (m - 5) / (8 * m * c)
            + mp.mpf(m - 1) * (m - 2) / (12 * m) * s ** 2 / c ** 3)


class C:
    def __init__(self, beta, m, dps):
        mp.mp.dps = dps
        self.beta = mp.mpf(beta)
        self.m = m
        NM = int(1.6 * float(beta)) + 90
        self.NM = NM
        e = mp.e ** (-self.beta)
        ih = [mp.besseli(n, self.beta) * e for n in range(NM + 2)]
        i1 = ih[1]
        self.r = [mp.mpf(0)] + [ih[n] / i1 for n in range(1, NM + 1)]
        self.rho = [mp.mpf(0)] + [
            (ih[n + 1] - ih[n] * (1 - mp.mpf(n) / self.beta)) / i1
            for n in range(1, NM + 1)]
        self.rp = [self.r[n] ** (m - 1) for n in range(NM + 1)]
        self.rq = [self.r[n] ** m for n in range(NM + 1)]
        self.w2 = [mp.mpf(n) ** 2 for n in range(NM + 1)]
        self.alt = [mp.mpf(n) ** 2 * mp.mpf((-1) ** (n + 1)) for n in range(NM + 1)]

    def psi(self, th):
        m, NM = self.m, self.NM
        s1 = mp.mpf(0)
        s2 = mp.mpf(0)
        if th == 0:
            for n in range(1, NM + 1):
                w = self.w2[n]
                s1 += w * self.rp[n] * self.rho[n]
                s2 += w * self.rq[n]
        elif th == PI:
            for n in range(1, NM + 1):
                w = self.alt[n]
                s1 += w * self.rp[n] * self.rho[n]
                s2 += w * self.rq[n]
        else:
            for n in range(1, NM + 1):
                w = mp.mpf(n) * mp.sin(n * th)
                s1 += w * self.rp[n] * self.rho[n]
                s2 += w * self.rq[n]
        return m / self.beta - m * s1 / s2

    def eta(self, t):
        return self.psi(t) - self.m * (1 - mp.cos(t / self.m))

    def Dphi(self, s):
        m = self.m
        return 2 * m * mp.sin(PI / (2 * m)) * mp.sin((PI / 2 - s) / m)

    def E(self, s):
        b = self.beta
        m = self.m
        return ((self.psi(PI - s) - self.psi(s)) - self.Dphi(s)
                - (Bf(PI - s, m) - Bf(s, m)) / b ** 2)

    def C3(self, s):
        return self.beta ** 3 * abs(self.E(s)) / (2 * mp.cos(s))


import os
_m = os.environ.get("C2AM", sys.argv[1] if len(sys.argv) > 1 else "4")
_b = os.environ.get("C2AB", sys.argv[2] if len(sys.argv) > 2 else "6,10,50,200")
m = int(_m)
betas = [mp.mpf(x) for x in _b.split(",")]
SGRID = ["0", "0.002", "0.005", "0.01", "0.02", "0.05", "0.1", "0.2", "0.3",
         "0.5", "0.8", "1.0", "1.2", "1.5"]
print("\n== m=%d : E(s,beta), C3=beta^3|E|/(2cos s), beta*eta ==" % m)
for b in betas:
    bf = float(b)
    dps = 60 if bf <= 10 else (90 if bf <= 20 else (120 if bf <= 50 else (150 if bf <= 100 else 190)))
    tt = time.time()
    Cc = C(b, m, dps)
    print("\nbeta=%s (dps=%d, build %.1fs)" % (mp.nstr(b, 4), dps, time.time() - tt))
    print("   s          E                 C3              beta*eta(pi-s)   beta*eta(s)")
    for ss in SGRID:
        s = mp.mpf(ss)
        E = Cc.E(s)
        C3 = Cc.C3(s)
        print("   %-8s %-16s %-15s %-15s %-15s" % (
            ss, mp.nstr(E, 9), mp.nstr(C3, 9),
            mp.nstr(b * Cc.eta(PI - s), 9), mp.nstr(b * Cc.eta(s), 9)))
        guard("grid")
print("\ndone %.1fs" % (time.time() - t0))
