# c2attack29_final.py -- C2ATTACK-29 final numerics
#   exact: psi(theta)=m/beta - m * sum n Ihat^{m-1} dIhat sin / sum n Ihat^m sin  (Ihat=e^{-beta}I)
#          [equivalently m(1+1/beta) - m * sum n I^{m-1} I' sin / sum n I^m sin  with unnormalised I]
#   Delta(s)=psi(pi-s)-psi(s); Delta_phi(s)=2m sin(pi/2m) sin((pi/2-s)/m)
#   Lambda(s,beta)=(Delta-Delta_phi)/(2cos s); eta(theta)=psi(theta)-m(1-cos(theta/m))
import sys
import time
import mpmath as mp

DPS = int(sys.argv[1]) if len(sys.argv) > 1 else 110
mp.mp.dps = DPS
t0 = time.time()
PI = mp.pi
print("EST PEAK: 0.0000 GB (mpmath scalars, dps=%d)" % DPS)
_ih = {}


def guard(tag=""):
    if time.time() - t0 > 880:
        print("TIME GUARD(%s) at %.0fs" % (tag, time.time() - t0))
        raise SystemExit(3)


def get_ih(beta):
    key = str(beta)
    if key not in _ih:
        NM = int(1.6 * float(beta)) + 90
        e = mp.e ** (-mp.mpf(beta))
        _ih[key] = (NM, [mp.besseli(n, mp.mpf(beta)) * e for n in range(NM + 2)])
    return _ih[key]


class C:
    def __init__(self, beta, m):
        self.beta = mp.mpf(beta)
        self.m = m
        self.NM, ih = get_ih(beta)
        i1 = ih[1]
        self.r = [mp.mpf(0)] + [ih[n] / i1 for n in range(1, self.NM + 1)]
        self.rho = [mp.mpf(0)] + [
            (ih[n + 1] - ih[n] * (1 - mp.mpf(n) / self.beta)) / i1 for n in range(1, self.NM + 1)]

    def psi(self, th):
        m, NM = self.m, self.NM
        s1 = mp.mpf(0)
        s2 = mp.mpf(0)
        for n in range(1, NM + 1):
            rn = self.r[n]
            if th == 0:
                w = mp.mpf(n) ** 2
            elif th == PI:
                w = mp.mpf(n) ** 2 * mp.mpf((-1) ** (n + 1))
            else:
                w = mp.mpf(n) * mp.sin(n * th)
            s1 += w * rn ** (m - 1) * self.rho[n]
            s2 += w * rn ** m
        return m / self.beta - m * s1 / s2

    def Dphi(self, s):
        m = self.m
        return 2 * m * mp.sin(PI / (2 * m)) * mp.sin((PI / 2 - s) / m)

    def Delta(self, s):
        return self.psi(PI - s) - self.psi(s)

    def Lam(self, s):
        return (self.Delta(s) - self.Dphi(s)) / (2 * mp.cos(s))


print("\n== (A) required table: sup_{0<s<pi/2} Lambda(s,beta) ==")
for m in (4, 9, 16):
    kap = 1 - mp.mpf(m) * mp.sin(PI / (2 * m)) ** 2
    print("  m=%d  kappa=%s" % (m, mp.nstr(kap, 10)))
    for bs in ("6", "10", "20", "50", "100"):
        Cc = C(bs, m)
        best, arg = None, None
        for j in range(1, 64):
            s = (PI / 2) * mp.mpf(j) / 64
            v = Cc.Lam(s)
            if best is None or v > best:
                best, arg = v, s
        lo, hi = max(mp.mpf('1e-9'), arg - (PI / 2) / 64), min(PI / 2 - mp.mpf('1e-6'), arg + (PI / 2) / 64)
        for j in range(1, 25):
            s = lo + (hi - lo) * mp.mpf(j) / 25
            v = Cc.Lam(s)
            if v > best:
                best, arg = v, s
        L0 = (Cc.psi(PI) - Cc.psi(0) - Cc.Dphi(0)) / 2
        Lc = Cc.Lam(PI / 2 - mp.mpf('0.001'))
        print("    beta=%-4s sup=%-14s arg=%-8s  Lam(0)=%-14s Lam(corner)=%-14s  sup-kappa=%s" % (
            bs, mp.nstr(best, 8), mp.nstr(arg, 5), mp.nstr(L0, 8), mp.nstr(Lc, 8), mp.nstr(best - kap, 4)))
        guard("A")

print("\n== (B) beta-scan sup_s Lambda (kappa comparison) ==")
for m in (4, 9, 16):
    kap = 1 - mp.mpf(m) * mp.sin(PI / (2 * m)) ** 2
    row = []
    for bs in ("6", "8", "12", "18", "26", "38", "56", "80", "120", "160", "200"):
        Cc = C(bs, m)
        best = None
        for j in range(1, 41):
            s = (PI / 2) * mp.mpf(j) / 40
            v = Cc.Lam(s)
            if best is None or v > best:
                best = v
        row.append((bs, best))
        guard("B")
    mx = max(v for _, v in row)
    print("  m=%2d kappa=%s  max_scan=%s" % (m, mp.nstr(kap, 8), mp.nstr(mx, 8)))
    print("     " + "  ".join("%s:%s" % (b, mp.nstr(v, 4)) for b, v in row))

print("\n== (C) beta*eta(theta,beta) -> 3(m-1)/2 (interior) and (3m-5)/2 (theta=pi) ==")
for m in (4, 9, 16):
    cs = mp.mpf(3 * (m - 1)) / 2
    cb = mp.mpf(3 * m - 5) / 2
    print("  m=%d  interior target=%s  boundary target=%s" % (m, cs, cb))
    for bs in ("10", "20", "50", "100", "200"):
        Cc = C(bs, m)
        v1 = Cc.beta * (Cc.psi(mp.mpf("0.6")) - m * (1 - mp.cos(mp.mpf("0.6") / m)))
        v2 = Cc.beta * (Cc.psi(PI / 2) - m * (1 - mp.cos(PI / (2 * m))))
        v3 = Cc.beta * (Cc.psi(PI) - m * (1 - mp.cos(PI / m)))
        print("     beta=%-4s  beta*eta(0.6)=%-14s  beta*eta(pi/2)=%-14s  beta*eta(pi)=%-14s" % (
            bs, mp.nstr(v1, 10), mp.nstr(v2, 10), mp.nstr(v3, 10)))
        guard("C")

print("\n== (D) corner slope: psi'(pi/2) via central difference, and sin(pi/2m) ==")
for m in (4, 9, 16):
    print("  m=%d  sin(pi/2m)=%s" % (m, mp.nstr(mp.sin(PI / (2 * m)), 10)))
    for bs in ("10", "50", "100"):
        Cc = C(bs, m)
        h = mp.mpf("1e-6")
        d = (Cc.psi(PI / 2 + h) - Cc.psi(PI / 2 - h)) / (2 * h)
        print("     beta=%-4s  psi'(pi/2)=%-16s  psi'-sin=%s" % (bs, mp.nstr(d, 12), mp.nstr(d - mp.sin(PI / (2 * m)), 6)))
        guard("D")

print("\n== (F) Lambda_inf(s) = [B(pi-s)-B(s)]/(2 cos s),  B(t)=(m-1)(m-5)/(8m c)+(m-1)(m-2)/(12m) s^2/c^3 ==")


def Bf(t, m):
    c = mp.cos(t / m)
    s = mp.sin(t / m)
    return (mp.mpf(m - 1) * (m - 5) / (8 * m * c)
            + mp.mpf(m - 1) * (m - 2) / (12 * m) * s ** 2 / c ** 3)


def Linf(s, m):
    return (Bf(PI - s, m) - Bf(s, m)) / (2 * mp.cos(s))


for m in (4, 9, 16):
    best = None
    arg = None
    for j in range(1, 129):
        s = (PI / 2) * mp.mpf(j) / 128
        v = Linf(s, m)
        if best is None or v > best:
            best, arg = v, s
    print("  m=%2d  sup_s Lambda_inf=%s at s=%s ; Lambda_inf(pi/2)=%s ; Lambda_inf(0)=%s" % (
        m, mp.nstr(best, 8), mp.nstr(arg, 5), mp.nstr(Linf(PI / 2 - mp.mpf('1e-6'), m), 8),
        mp.nstr(Linf(0, m), 8)))
    print("        predicted b^2*Lambda at the argmax: beta=50: %s  beta=100: %s  (compare scan)" % (
        mp.nstr(2500 * Linf(arg, m), 6), mp.nstr(10000 * Linf(arg, m), 6)))

print("\n== (E) machine check: convolution identity g_2(t)=I_0(2 beta cos(t/2)) vs sum I_n^2 e^{int} ==")
for bs in ("1", "5", "20"):
    beta = mp.mpf(bs)
    NM = get_ih(beta)[0]
    _, ih = get_ih(beta)
    # unnormalised I_n = e^{beta} Ihat_n
    I = [ih[n] * mp.e ** beta for n in range(0, NM + 1)]
    worst = 0
    for ts in ("0.4", "1.1", "2.0", "3.0"):
        t = mp.mpf(ts)
        lhs = mp.besseli(0, 2 * beta * mp.cos(t / 2))
        rhs = sum(I[abs(n)] ** 2 * mp.cos(n * t) for n in range(-NM, NM + 1))
        rel = abs(lhs - rhs) / abs(lhs)
        worst = max(worst, rel)
    print("   beta=%-3s  max rel.diff = %s" % (bs, mp.nstr(worst, 4)))

print("\ndone %.1fs" % (time.time() - t0))
