# c2attack33_table.py -- required tables for (R3)
#   E(s,beta) = Delta - Dphi - [B(pi-s)-B(s)]/beta^2
#   C3(s,beta) = beta^3 |E| / (2 cos s)
# outputs:
#   (1) sup_s C3 over s in (0,pi/2], plus the values at the required s grid
#   (2) C3 at s=0 (endpoint, boundary layer)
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


BETAS = ["6", "8", "10", "12", "14", "16", "20", "30", "50", "100", "200"]
SREQ = ["0.1", "0.5", "0.8", "1.2", "1.5"]
print("\n=== (1) C3(s,beta) at required s; sup over fine s grid (excluding s<0.02) ===")
for m in (4, 9, 16):
    print("\n--- m=%d ---" % m)
    for bs in BETAS:
        bf = float(bs)
        dps = 60 if bf <= 10 else (90 if bf <= 20 else (120 if bf <= 50 else (150 if bf <= 100 else 190)))
        Cc = C(bs, m, dps)
        vals = []
        for ss in SREQ:
            vals.append(Cc.C3(mp.mpf(ss)))
        # fine sup: 200 points in (0,pi/2]; skip s<0.02 which is the boundary layer
        best, arg = None, None
        for j in range(1, 201):
            s = (PI / 2) * mp.mpf(j) / 200
            if s < mp.mpf("0.02"):
                continue
            v = Cc.C3(s)
            if best is None or v > best:
                best, arg = v, s
        # refine
        if arg is not None:
            lo = max(mp.mpf("0.02"), arg - (PI / 2) / 200)
            hi = min(PI / 2, arg + (PI / 2) / 200)
            for j in range(1, 21):
                s = lo + (hi - lo) * mp.mpf(j) / 20
                v = Cc.C3(s)
                if v > best:
                    best, arg = v, s
        print("  beta=%-4s C3(req s)=%s | sup=%s at s=%s" % (
            bs, "  ".join(mp.nstr(v, 6) for v in vals), mp.nstr(best, 6), mp.nstr(arg, 5)))
        guard("tab1")

print("\n=== (2) endpoint s=0: E(0), C3(0) and beta*(Delta-Dphi)(0) ===")
for m in (4, 9, 16):
    print("\n--- m=%d ---" % m)
    for bs in BETAS:
        bf = float(bs)
        dps = 60 if bf <= 10 else (90 if bf <= 20 else (120 if bf <= 50 else (150 if bf <= 100 else 190)))
        Cc = C(bs, m, dps)
        E0 = Cc.E(mp.mpf(0))
        C30 = Cc.C3(mp.mpf(0))
        # Delta(0)-Dphi(0) = E0 + (B(pi)-B(0))/b^2
        dd = E0 + (Bf(PI, m) - Bf(mp.mpf(0), m)) / Cc.beta ** 2
        print("  beta=%-4s E(0)=%-15s C3(0)=%-14s  beta*(Delta-Dphi)(0)=%-14s" % (
            bs, mp.nstr(E0, 9), mp.nstr(C30, 9), mp.nstr(Cc.beta * dd, 9)))
        guard("tab2")
print("\ndone %.1fs" % (time.time() - t0))
