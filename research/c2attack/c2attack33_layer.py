# c2attack33_layer.py -- boundary layer profile and corrected sup
#   C3(s,b) = b^3 |E| /(2 cos s),  E = Delta - Dphi - [B(pi-s)-B(s)]/b^2
# (A) layer profile C3(c/beta) for c in a list, several beta
# (B) sup over s in [2/beta, pi/2-1e-3] and the corner value from E'(pi/2)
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


CS = ["0.5", "1", "1.5", "2", "2.5", "3", "4", "5", "6", "8", "10", "14"]
print("\n=== (A) layer profile: C3(c/beta) ===")
for m in (4, 9, 16):
    print("\n--- m=%d ---" % m)
    for bs in ("10", "20", "50", "100", "200"):
        bf = float(bs)
        dps = 90 if bf <= 20 else (120 if bf <= 50 else (150 if bf <= 100 else 190))
        Cc = C(bs, m, dps)
        vals = []
        for cs in CS:
            s = mp.mpf(cs) / Cc.beta
            vals.append(Cc.C3(s))
        print("  beta=%-4s " % bs + "  ".join("%s:%s" % (c, mp.nstr(v, 5)) for c, v in zip(CS, vals)))
        guard("A")

print("\n=== (B) corrected sup: s in [2/beta, pi/2-1e-3] + corner from E'(pi/2) ===")
for m in (4, 9, 16):
    print("\n--- m=%d ---" % m)
    for bs in ("6", "8", "10", "12", "14", "16", "20", "30", "50", "100", "200"):
        bf = float(bs)
        dps = 60 if bf <= 10 else (90 if bf <= 20 else (120 if bf <= 50 else (150 if bf <= 100 else 190)))
        Cc = C(bs, m, dps)
        b = Cc.beta
        lo = 2 / b
        if lo < mp.mpf("1e-4"):
            lo = mp.mpf("1e-4")
        hi = PI / 2 - mp.mpf("1e-3")
        best, arg = None, None
        N = 120
        for j in range(N + 1):
            s = lo + (hi - lo) * mp.mpf(j) / N
            v = Cc.C3(s)
            if best is None or v > best:
                best, arg = v, s
        # refine
        lo2 = max(lo, arg - (hi - lo) / N)
        hi2 = min(hi, arg + (hi - lo) / N)
        for j in range(1, 30):
            s = lo2 + (hi2 - lo2) * mp.mpf(j) / 30
            v = Cc.C3(s)
            if v > best:
                best, arg = v, s
        guard("B1")
        # corner: E is odd about pi/2; C3(corner) = b^3 |E'(pi/2)|/2
        h = mp.mpf("1e-4")
        Ep = (Cc.E(PI / 2 + h) - Cc.E(PI / 2 - h)) / (2 * h)
        C3c = b ** 3 * abs(Ep) / 2
        print("  beta=%-4s sup=%-13s at s=%-8s corner=%-12s  overall=%-13s" % (
            bs, mp.nstr(best, 7), mp.nstr(arg, 5), mp.nstr(C3c, 7),
            mp.nstr(max(best, C3c), 7)))
        guard("B2")
print("\ndone %.1fs" % (time.time() - t0))
