# c2attack33_scan.py -- beta-scan of sup_{s>=0.1} C3, and layer collapse check
import sys
import time
import mpmath as mp

PI = mp.pi
t0 = time.time()
print("EST PEAK: 0.0000 GB (mpmath scalars)")


def guard(tag=""):
    if time.time() - t0 > 800:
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


BETAS = ["6", "8", "10", "12", "14", "16", "20", "25", "30", "40", "50", "75",
         "100", "150", "200", "300", "400"]
print("\n=== sup_{s in [0.1, pi/2-1e-3]} C3, dense in s ===")
for m in (4, 9, 16):
    print("\n--- m=%d ---" % m)
    for bs in BETAS:
        bf = float(bs)
        dps = 70 if bf <= 10 else (90 if bf <= 20 else (120 if bf <= 50 else (150 if bf <= 100 else 190)))
        Cc = C(bs, m, dps)
        best, arg = None, None
        N = 150
        for j in range(N + 1):
            s = mp.mpf("0.1") + (PI / 2 - mp.mpf("0.1") - mp.mpf("1e-3")) * mp.mpf(j) / N
            v = Cc.C3(s)
            if best is None or v > best:
                best, arg = v, s
        lo = max(mp.mpf("0.1"), arg - mp.mpf("0.02"))
        hi = min(PI / 2 - mp.mpf("1e-3"), arg + mp.mpf("0.02"))
        for j in range(1, 25):
            s = lo + (hi - lo) * mp.mpf(j) / 25
            v = Cc.C3(s)
            if v > best:
                best, arg = v, s
        print("  beta=%-4s sup=%-12s at s=%s" % (bs, mp.nstr(best, 7), mp.nstr(arg, 5)))
        guard("scan")
print("\ndone %.1fs" % (time.time() - t0))
