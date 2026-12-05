# c2attack36_final.py -- (L1)/(L2) numerics, adaptive precision (cancellation-aware)
#  log(-g_m'(t)) = m*beta + log(2 sum_{n>=1} n * ihat_n^m * sin(nt)),
#  ihat_n = e^{-beta} I_n(beta).  Cancellation depth ~ m*beta*(1-cos(t/m))/ln10 digits.
import time
import mpmath as mp

PI = mp.pi
t0 = time.time()
print("EST PEAK: 0.0001 GB (mpmath scalars)")
print("START", time.strftime("%H:%M:%S"))


def guard(lim=235):
    if time.time() - t0 > lim:
        print("TIME GUARD at %.0fs" % (time.time() - t0))
        raise SystemExit(3)


def Bf(t, m):
    c = mp.cos(t / m)
    s = mp.sin(t / m)
    return ((m - 1) * (m - 5) / (8 * m * c)
            + (m - 1) * (m - 2) / (12 * m) * s ** 2 / c ** 3)


def ell(m):
    return -(mp.mpf(m - 1) / 2) * mp.log(2 * PI) - mp.log(m) / 2


class S:
    def __init__(self, beta, m, extra=30):
        self.b = mp.mpf(beta)
        self.m = m
        # cancellation-aware precision
        worst = float(self.b) * m * (1 - mp.cos(PI / m))  # max deficit at t=pi
        dps = int(50 + worst / 2.3026 + extra)
        mp.mp.dps = dps
        self.dps = dps
        self.b = mp.mpf(beta)
        N = int(1.75 * float(beta)) + 95
        self.N = N
        e = mp.e ** (-self.b)
        self.ih = [mp.besseli(n, self.b) * e for n in range(N + 2)]
        self.rq = [self.ih[n] ** m for n in range(N + 1)]

    def lognegderiv(self, t):
        s = mp.mpf(0)
        for n in range(1, self.N + 1):
            s += n * self.rq[n] * mp.sin(n * t)
        return self.m * self.b + mp.log(2 * s)

    def gpp_logabs(self, t):
        s = mp.mpf(0)
        for n in range(1, self.N + 1):
            s += n * n * self.rq[n] * mp.cos(n * t)
        return self.m * self.b + mp.log(2 * abs(s))


def Dphi(s, m):
    return 2 * m * mp.sin(PI / (2 * m)) * mp.sin((PI / 2 - s) / m)


print("\n=== (A) L1: b^2 R3 = b^2 [D - ell - B/b] ===")
TS = ["0.1", "0.31416", "0.7854", "1.25664", "1.5708", "1.88496", "2.35619", "2.82743", "3.04159"]
for m in (4, 9, 16):
    print("\n--- m=%d  ell_m=%s ---" % (m, mp.nstr(ell(m), 12)))
    for bs in ("6", "10", "15", "20", "50", "200"):
        st = S(bs, m)
        b = st.b
        row = []
        for ts in TS:
            t = mp.mpf(ts)
            c = mp.cos(t / m)
            L = st.lognegderiv(t)
            base = (b * m * c + mp.log(b) + mp.log(mp.sin(t / m))
                    - mp.mpf(m - 1) / 2 * mp.log(b * c))
            R3 = (L - base) - ell(m) - Bf(t, m) / b
            row.append((ts, R3 * b * b))
        print("  b=%-4s dps=%d  " % (bs, st.dps)
              + " ".join("%s:%.4g" % (r[0][:7], float(r[1])) for r in row))
        print("        max|b^2 R3| = %.6g" % max(abs(float(r[1])) for r in row))
        guard()

print("\n=== (B) L2: a = lim [log R_m(0) + beta Dphi(0) - log beta] ===")
for m in (4, 9, 16):
    af = mp.log(2 * m * mp.sin(PI / m) ** 2) - mp.mpf(m - 1) / 2 * mp.log(mp.cos(PI / m))
    print("\n--- m=%d  a_formula=%s ---" % (m, mp.nstr(af, 14)))
    prev = None
    for bs in ("20", "50", "100", "200"):
        st = S(bs, m)
        b = st.b
        logR = st.gpp_logabs(PI) - st.gpp_logabs(mp.mpf(0))
        a_num = logR + b * Dphi(mp.mpf(0), m) - mp.log(b)
        d = a_num - af
        print("  b=%-4s logR=%-14s a_num=%-14s a_num-a=%s  (b*(a_num-a)=%s)"
              % (bs, mp.nstr(logR, 10), mp.nstr(a_num, 10), mp.nstr(d, 5),
                 mp.nstr(d * b, 5)))
        guard()

print("\n=== (C) layer: Lambda(s), s=zeta/beta ===")
for m in (4, 9, 16):
    print("\n--- m=%d ---" % m)
    for bs in ("20", "100"):
        st = S(bs, m)
        b = st.b
        h = b * mp.mpf("1e-6")
        stp = S(bs, m)  # placeholder
        # psi by beta-difference of log(-g') is ill-conditioned; use exact psi formula
        for zs in ("0.001", "0.3", "1", "2", "3", "5", "8"):
            z = mp.mpf(zs)
            s = z / b
            # Delta = psi(pi-s) - psi(s) ; psi = m/b - m*S1/S2 with ihat-derivative
            mp.mp.dps = st.dps
            def S1S2(th):
                s1 = mp.mpf(0)
                s2 = mp.mpf(0)
                for n in range(1, st.N + 1):
                    d = (st.ih[n - 1] + st.ih[n + 1]) / 2 - st.ih[n]
                    sn = mp.sin(n * th) if th not in (0, PI) else (
                        0 if th == 0 else mp.mpf((-1) ** (n + 1)))
                    s1 += n * st.ih[n] ** (m - 1) * d * sn
                    s2 += n * st.ih[n] ** m * sn
                return s1, s2
            s1a, s2a = S1S2(PI - s)
            s1b, s2b = S1S2(s)
            psi_a = m / b - m * s1a / s2a
            psi_b = m / b - m * s1b / s2b
            Delta = psi_a - psi_b
            Lam = (Delta - Dphi(s, m)) / (2 * mp.cos(s))
            # prediction: Lam = -(zeta sin(pi/m)/b) e^{-d}/((1-e^{-d}) cos s), d=2 zeta sin(pi/m)
            d_ = 2 * z * mp.sin(PI / m)
            pred = -(z * mp.sin(PI / m) / b) * mp.e ** (-d_) / ((1 - mp.e ** (-d_)) * mp.cos(s))
            print("  b=%-4s z=%-6s Lambda=%-16s pred=%-16s ratio=%s"
                  % (bs, zs, mp.nstr(Lam, 8), mp.nstr(pred, 8), mp.nstr(Lam / pred, 6)))
        guard()

print("\nDONE %.1f s" % (time.time() - t0))
