# c2attack29_table.py -- C2ATTACK-29: high-precision numerics for (N-Lap).
#   psi(theta) = m(1+1/beta) - m * sum n Ihat^{m-1} dIhat sin / sum n Ihat^m sin
#   Delta(s) = psi(pi-s)-psi(s),  Delta_phi(s) = 2m sin(pi/2m) sin((pi/2-s)/m)
#   Lambda(s,beta) = (Delta-Delta_phi)/(2 cos s)
#   1/beta test: resid_beta(t) = beta*[log(-g') - (beta m cos(t/m)+log beta
#                 -(m-1)/2 log(beta cos(t/m)) + log sin(t/m))] = beta*A + B(t) + O(1/beta)
#   B(t) = (m-1)(m-5)/(8 m c) + (m-1)(m-2)/(12 m c^3) sin(t/m)
import sys
import time
import mpmath as mp

DPS = int(sys.argv[1]) if len(sys.argv) > 1 else 90
mp.mp.dps = DPS
t0 = time.time()
PI = mp.pi
print("EST PEAK: 0.0000 GB (mpmath scalars, dps=%d)" % DPS)

_ihcache = {}


def guard(tag=""):
    if time.time() - t0 > 900:
        print("TIME GUARD(%s) at %.0fs" % (tag, time.time() - t0))
        raise SystemExit(3)


def NMfor(beta):
    return int(1.5 * float(beta)) + 80


def ihat_list(beta):
    key = str(beta)
    if key not in _ihcache:
        NM = NMfor(beta)
        e = mp.e ** (-mp.mpf(beta))
        _ihcache[key] = (NM, [mp.besseli(n, mp.mpf(beta)) * e for n in range(NM + 2)])
    NM, ih = _ihcache[key]
    return NM, ih


class Ctx:
    def __init__(self, beta, m):
        self.beta = mp.mpf(beta)
        self.m = m
        self.NM, ih = ihat_list(beta)
        i1 = ih[1]
        self.i1 = i1
        self.r = [mp.mpf(0)] + [ih[n] / i1 for n in range(1, self.NM + 1)]
        self.rho = [mp.mpf(0)] + [
            (ih[n + 1] - ih[n] * (1 - mp.mpf(n) / self.beta)) / i1 for n in range(1, self.NM + 1)
        ]
        self.logi1 = mp.log(i1)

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
        return m * (1 + 1 / self.beta) - m * s1 / s2

    def Dphi(self, s):
        m = self.m
        return 2 * m * mp.sin(PI / (2 * m)) * mp.sin((PI / 2 - s) / m)

    def Delta(self, s):
        return self.psi(PI - s) - self.psi(s)

    def Lambda(self, s):
        return (self.Delta(s) - self.Dphi(s)) / (2 * mp.cos(s))

    def logm_gprime(self, t):
        m, NM = self.m, self.NM
        Sig = mp.mpf(0)
        for n in range(1, NM + 1):
            Sig += mp.mpf(n) * self.r[n] ** m * mp.sin(n * t)
        return mp.log(2) + m * self.beta + m * self.logi1 + mp.log(Sig)

    def resid_beta(self, t):
        m, beta = self.m, self.beta
        c = mp.cos(t / m)
        L = self.logm_gprime(t)
        main = beta * m * c + mp.log(beta) - mp.mpf(m - 1) / 2 * mp.log(beta * c) + mp.log(mp.sin(t / m))
        return beta * (L - main)


def Bform(t, m):
    c = mp.cos(t / m)
    s = mp.sin(t / m)
    return ((m - 1) * (m - 5) / (8 * m * c)
            + mp.mpf(m - 1) * (m - 2) / (12 * m * c ** 3) * s)


def supLambda(C, J=64):
    best = None
    arg = None
    for j in range(1, J):
        s = (PI / 2) * mp.mpf(j) / J
        L = C.Lambda(s)
        if best is None or L > best:
            best, arg = L, s
    lo = max(mp.mpf('1e-9'), arg - (PI / 2) / J)
    hi = min(PI / 2 - mp.mpf('1e-10'), arg + (PI / 2) / J)
    for j in range(1, 25):
        s = lo + (hi - lo) * mp.mpf(j) / 25
        L = C.Lambda(s)
        if L > best:
            best, arg = L, s
    return best, arg


print("\n== (T1) sup_s Lambda(s,beta); required table beta=6/10/20/50/100 ==")
for m in (4, 9, 16):
    kap = 1 - mp.mpf(m) * mp.sin(PI / (2 * m)) ** 2
    print("  -- m=%d  kappa=%s --" % (m, mp.nstr(kap, 10)))
    for bs in ("6", "10", "20", "50", "100"):
        C = Ctx(bs, m)
        best, arg = supLambda(C)
        L0 = (C.psi(PI) - C.psi(0) - C.Dphi(0)) / 2
        Lc = C.Lambda(PI / 2 - mp.mpf('0.001'))
        print("     beta=%-4s sup=%s at s=%s | Lam(s->0)=%s | Lam(corner)=%s | sup-kappa=%s" % (
            bs, mp.nstr(best, 8), mp.nstr(arg, 5), mp.nstr(L0, 8), mp.nstr(Lc, 8),
            mp.nstr(best - kap, 4)))
        guard("T1")

print("\n== (T2) beta-scan: sup_s Lambda for beta in [6,200] ==")
for m in (4, 9, 16):
    kap = 1 - mp.mpf(m) * mp.sin(PI / (2 * m)) ** 2
    print("   m=%2d  kappa=%s" % (m, mp.nstr(kap, 8)))
    out = []
    for bs in ("6", "8", "12", "18", "26", "38", "56", "80", "120", "200"):
        C = Ctx(bs, m)
        best, arg = supLambda(C, J=40)
        out.append((bs, best))
        guard("T2")
    print("      " + "  ".join("%s:%s" % (b, mp.nstr(v, 5)) for b, v in out))
    print("      max over scan = %s  (kappa=%s)" % (
        mp.nstr(max(v for _, v in out), 8), mp.nstr(kap, 8)))

print("\n== (T3) B(t): [resid(t)-resid(t0)] vs [Bform(t)-Bform(t0)] ==")
for m in (4, 9):
    for bs in ("30", "60", "120"):
        C = Ctx(bs, m)
        print("   -- m=%d beta=%s --" % (m, bs))
        tt0 = mp.mpf("0.4")
        r0 = C.resid_beta(tt0)
        b0 = Bform(tt0, m)
        for ts in ("0.8", "1.2", "1.7", "2.2", "2.7"):
            t = mp.mpf(ts)
            print("      t=%-4s  residdiff=%-16s  Bdiff=%-16s  error=%s" % (
                ts, mp.nstr(C.resid_beta(t) - r0, 12), mp.nstr(Bform(t, m) - b0, 12),
                mp.nstr((C.resid_beta(t) - r0) - (Bform(t, m) - b0), 6)))
        guard("T3")

print("\n== (T4) beta*eta(theta,beta) vs 3(m-1)/2 ==")
for m in (4, 9, 16):
    cstar = mp.mpf(3 * (m - 1)) / 2
    print("   m=%d  3(m-1)/2 = %s" % (m, cstar))
    for bs in ("10", "20", "50", "100"):
        C = Ctx(bs, m)
        vals = []
        for ths in ("0.6", "1.2", "1.5707963"):
            th = mp.mpf(ths)
            vals.append(C.beta * (C.psi(th) - m * (1 - mp.cos(th / m))))
        print("      beta=%-4s  beta*eta/ (3(m-1)/2) = %s" % (
            bs, " / ".join(mp.nstr(v / cstar, 10) for v in vals)))
        guard("T4")

print("\ndone %.1fs" % (time.time() - t0))
