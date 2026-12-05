# c2attack36_S.py -- (L1) with the explicit second-saddle term S included.
#  R3S = log(-g'(t)) - [main + ell + B/beta + S] ;  S = log(1 - rho e^{-delta})
#  delta = 2 beta m sin(pi/m) sin((pi-t)/m)
#  rho   = (cos(t/m)/cos((2pi-t)/m))^((m-1)/2) * sin((2pi-t)/m)/sin(t/m)
#  also dS/dbeta = rho e^{-delta} * (delta/beta) / (1 - rho e^{-delta})
import time
import mpmath as mp

PI = mp.pi
t0 = time.time()
print("EST PEAK: 0.0001 GB")
print("START", time.strftime("%H:%M:%S"))


def guard(lim=235):
    if time.time() - t0 > lim:
        print("TIME GUARD %.0fs" % (time.time() - t0))
        raise SystemExit(3)


def Bf(t, m):
    c = mp.cos(t / m)
    s = mp.sin(t / m)
    return ((m - 1) * (m - 5) / (8 * m * c)
            + (m - 1) * (m - 2) / (12 * m) * s ** 2 / c ** 3)


def ell(m):
    return -(mp.mpf(m - 1) / 2) * mp.log(2 * PI) - mp.log(m) / 2


def Sit(t, beta, m):
    tm = t / m
    t2 = (2 * PI - t) / m
    delta = 2 * beta * m * mp.sin(PI / m) * mp.sin((PI - t) / m)
    rho = ((mp.cos(tm) / mp.cos(t2)) ** (mp.mpf(m - 1) / 2)) * mp.sin(t2) / mp.sin(tm)
    x = rho * mp.e ** (-delta)
    return mp.log(1 - x), x, delta


class S:
    def __init__(self, beta, m, extra=30):
        self.b = mp.mpf(beta)
        self.m = m
        worst = float(self.b) * m * (1 - mp.cos(PI / m))
        mp.mp.dps = int(50 + worst / 2.3026 + extra)
        self.dps = mp.mp.dps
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


print("\n=== b^2 * R3S  (with explicit two-saddle term S) ===")
TS = ["0.1", "0.31416", "0.7854", "1.25664", "1.5708", "1.88496", "2.35619", "2.82743", "3.04159"]
for m in (4, 9, 16):
    print("\n--- m=%d ---" % m)
    gmax = 0.0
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
            Sv, x, delta = Sit(t, b, m)
            R = (L - base) - ell(m) - Bf(t, m) / b - Sv
            row.append((ts, R * b * b))
        gmax = max(gmax, max(abs(float(r[1])) for r in row))
        print("  b=%-4s " % bs + " ".join("%s:%.4g" % (r[0][:7], float(r[1])) for r in row))
        guard()
    print("  MAX |b^2 R3S| = %.2f" % gmax)

print("\n=== S-derivative budget: b^3 |dS/dbeta| / (2 cos s) at s=pi-t, and sup over t ===")
for m in (4, 9, 16):
    print("\n--- m=%d ---" % m)
    for bs in ("6", "10", "20", "50"):
        b = mp.mpf(bs)
        worst = 0.0
        arg = None
        for ts in ["0.1", "0.3", "0.5", "0.7854", "1.0", "1.2", "1.5708", "2.0", "2.5", "2.8", "2.95", "3.04159"]:
            t = mp.mpf(ts)
            Sv, x, delta = Sit(t, b, m)
            dS = x * (delta / b) / (1 - x)
            s_ = PI - t
            c3 = abs(dS) * b ** 3 / (2 * mp.cos(s_)) if mp.cos(s_) != 0 else mp.mpf(0)
            if c3 > worst:
                worst, arg = c3, (ts, float(dS))
        print("  b=%-4s sup_t b^3|dS/dbeta|/(2cos s) = %.4g   at t=%s, dS=%.4g"
              % (bs, float(worst), arg[0], arg[1]))
        guard()

print("\n=== also: R3S at t->pi (s->0): compare Delta-Dphi with -1/beta ===")
print("DONE %.1f s" % (time.time() - t0))
