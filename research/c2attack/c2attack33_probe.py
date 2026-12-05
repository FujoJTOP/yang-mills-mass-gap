# c2attack33_probe.py -- diagnostic for (R3)
#   psi(theta) = m/beta - m * sum n Ihat^{m-1} dIhat sin(n th) / sum n Ihat^m sin(n th),  Ihat=e^{-beta}I
#   eta(t) = psi(t) - m(1-cos(t/m))
#   Delta(s) = psi(pi-s)-psi(s);  Dphi(s)=2m sin(pi/2m) sin((pi/2-s)/m)
#   E(s,beta) = Delta - Dphi - [B(pi-s)-B(s)]/beta^2
#   C3(s,beta) = beta^3 |E| / (2 cos s)
import sys
import time
import mpmath as mp

DPS = int(sys.argv[1]) if len(sys.argv) > 1 else 120
mp.mp.dps = DPS
PI = mp.pi
t0 = time.time()
print("EST PEAK: 0.0000 GB (mpmath scalars, dps=%d)" % DPS)


def guard(tag=""):
    if time.time() - t0 > 860:
        print("TIME GUARD(%s) at %.0fs" % (tag, time.time() - t0))
        raise SystemExit(3)


def Bf(t, m):
    c = mp.cos(t / m)
    s = mp.sin(t / m)
    return (mp.mpf(m - 1) * (m - 5) / (8 * m * c)
            + mp.mpf(m - 1) * (m - 2) / (12 * m) * s ** 2 / c ** 3)


class C:
    def __init__(self, beta, m):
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
        # precompute powers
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


SGRID = ["0", "0.002", "0.005", "0.01", "0.02", "0.05", "0.1", "0.2", "0.3",
         "0.5", "0.8", "1.0", "1.2", "1.5"]

print("\n== E(s,beta) and C3(s,beta)=beta^3|E|/(2cos s) ==")
for m in (4, 9, 16):
    print("\n--- m=%d ---" % m)
    for bs in ("6", "8", "10", "20", "50", "100", "200"):
        Cc = C(bs, m)
        row = []
        for ss in SGRID:
            s = mp.mpf(ss) if ss != "0" else mp.mpf(0)
            E = Cc.E(s)
            C3 = Cc.C3(s)
            row.append((ss, E, C3))
        print("beta=%s" % bs)
        for ss, E, C3 in row:
            print("   s=%-6s E=%-16s C3=%-14s" % (ss, mp.nstr(E, 8), mp.nstr(C3, 8)))
        guard("E")
print("\ndone %.1fs" % (time.time() - t0))
