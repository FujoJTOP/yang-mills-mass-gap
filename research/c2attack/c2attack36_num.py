# c2attack36_num.py -- (L1)/(L2) numerics for C2ATTACK-36
#  (A) L1: log(-g_m'(t)) - [beta*m*cos(t/m)+log beta+log sin(t/m)-((m-1)/2)log(beta c)]
#          = ell_m + B(t)/beta + R3 ;  ell_m = -((m-1)/2)log(2 pi) - (1/2)log m
#  (B) L2: log R_m(0) = -beta*Dphi(0)+log beta+a+O(1/beta),
#          a = log(2 m sin^2(pi/m)) - ((m-1)/2) log cos(pi/m)
#  (C) layer: Lambda(s)=(Delta-Dphi)/(2cos s) at s=zeta/beta ; predicted -e^{-2 zeta sin(pi/m)}/(2 beta)
import time
import mpmath as mp

PI = mp.pi
t0 = time.time()
print("EST PEAK: 0.0001 GB (mpmath scalars)")
print("START", time.strftime("%H:%M:%S"))


def guard(tag="", lim=230):
    if time.time() - t0 > lim:
        print("TIME GUARD(%s) at %.0fs" % (tag, time.time() - t0))
        raise SystemExit(3)


def Bf(t, m):
    c = mp.cos(t / m)
    s = mp.sin(t / m)
    return ((mp.mpf(m - 1) * (m - 5) / (8 * m * c))
            + (mp.mpf(m - 1) * (m - 2) / (12 * m)) * s ** 2 / c ** 3)


class S:
    """Bessel profile for given (beta,m)."""

    def __init__(self, beta, m, dps):
        mp.mp.dps = dps
        self.b = mp.mpf(beta)
        self.m = m
        N = int(1.75 * float(beta)) + 95
        self.N = N
        e = mp.e ** (-self.b)
        ih = [mp.besseli(n, self.b) * e for n in range(N + 2)]
        self.ih = ih
        self.rq = [ih[n] ** m for n in range(N + 1)]

    def lognegderiv(self, t):
        b, m, N, rq = self.b, self.m, self.N, self.rq
        s = mp.mpf(0)
        for n in range(1, N + 1):
            s += n * rq[n] * mp.sin(n * t)
        return m * b + mp.log(2 * s)

    def gpp(self, t):
        # -g_m''(t) = 2 sum n^2 I_n^m cos(nt) ; return that (positive at t=0)
        b, m, N, rq = self.b, self.m, self.N, self.rq
        s = mp.mpf(0)
        for n in range(1, N + 1):
            s += n * n * rq[n] * mp.cos(n * t)
        return 2 * s, m * b + mp.log(2 * s)

    def psi(self, th):
        # psi = -d_beta log Z = m/beta - m * (sum n I_n^{m-1} I_n' sin n th)/(sum n I_n^m sin n th)
        b, m, N, ih = self.b, self.m, self.N, self.ih
        # I_n' = (I_{n-1}+I_{n+1})/2 ; use normalized ihat: ihat' = (ihat_{n-1}+ihat_{n+1})/2 - ihat_n
        s1 = mp.mpf(0)
        s2 = mp.mpf(0)
        for n in range(1, N + 1):
            d = (ih[n - 1] + ih[n + 1]) / 2 - ih[n]
            term = n * ih[n] ** (m - 1) * d
            if th == 0:
                # sin(n*0)=0 ; series is zero. handled below
                pass
            elif th == PI:
                term *= mp.mpf((-1) ** (n + 1))
            else:
                term *= mp.sin(n * th)
            s1 += term
        for n in range(1, N + 1):
            term = n * ih[n] ** m
            if th == 0:
                pass
            elif th == PI:
                term *= mp.mpf((-1) ** (n + 1))
            else:
                term *= mp.sin(n * th)
            s2 += term
        return m / b - m * s1 / s2


def Dphi(s, m):
    return 2 * m * mp.sin(PI / (2 * m)) * mp.sin((PI / 2 - s) / m)


def ell(m):
    return -(mp.mpf(m - 1) / 2) * mp.log(2 * PI) - mp.log(m) / 2


print("\n=== (A) L1: constant ell_m and remainder R3 ===")
TS = ["0.1", "0.31416", "0.7854", "1.25664", "1.5708", "1.88496", "2.35619", "2.8274", "3.0416"]
for m in (4, 9, 16):
    print("\n--- m=%d   ell_m = %s ---" % (m, mp.nstr(ell(m), 12)))
    for bs in ("6", "10", "50", "200"):
        bf = float(bs)
        dps = 45 if bf <= 10 else (60 if bf <= 50 else 80)
        st = S(bs, m, dps)
        b = st.b
        out = []
        for ts in TS:
            t = mp.mpf(ts)
            c = mp.cos(t / m)
            L = st.lognegderiv(t)
            base = (b * m * c + mp.log(b) + mp.log(mp.sin(t / m))
                    - mp.mpf(m - 1) / 2 * mp.log(b * c))
            D = L - base
            R3 = D - ell(m) - Bf(t, m) / b
            out.append((ts, D, R3))
        Dmax = max(abs(v[1] - ell(m) - Bf(mp.mpf(v[0]), m) / b) for v in out)
        Rmax = max(abs(v[2]) for v in out)
        print("  beta=%-4s  max|R3|*b^2 = %s   max|D-ell| = %s"
              % (bs, mp.nstr(Rmax * b * b, 8), mp.nstr(Dmax, 8)))
        for ts, D, R3 in out:
            print("      t=%-8s D-ell=%-14s  b^2 R3=%s"
                  % (ts, mp.nstr(D - ell(m), 6), mp.nstr(R3 * b * b, 8)))
        guard("A")

print("\n=== (B) L2: a at t=pi ===")
for m in (4, 9, 16):
    af = mp.log(2 * m * mp.sin(PI / m) ** 2) - mp.mpf(m - 1) / 2 * mp.log(mp.cos(PI / m))
    print("\n--- m=%d   a_formula = %s ---" % (m, mp.nstr(af, 14)))
    for bs in ("20", "50", "100", "200"):
        bf = float(bs)
        dps = 60 if bf <= 50 else (90 if bf <= 100 else 120)
        st = S(bs, m, dps)
        b = st.b
        gp0 = st.gpp(mp.mpf(0))
        gppi = st.gpp(PI)
        # g_m''(0) <0 ; -g''(0)=2 sum n^2 I_n^m >0 (stored); at pi: -g''(pi) = 2 sum n^2 I_n^m (-1)^n
        logR = gppi[1] - gp0[1]
        D2 = logR + b * Dphi(mp.mpf(0), m) - mp.log(b)
        print("   beta=%-4s  log R_m(0)=%s   a_num=%s   a_num-a_formula=%s"
              % (bs, mp.nstr(logR, 10), mp.nstr(D2, 10), mp.nstr(D2 - af, 6)))
        guard("B")

print("\n=== (C) layer: Lambda(s) at s=zeta/beta ===")
for m in (4, 9, 16):
    print("\n--- m=%d   predicted Lambda = -exp(-2 zeta sin(pi/m))/(2 beta) ---" % m)
    for bs in ("20", "100"):
        bf = float(bs)
        dps = 60 if bf <= 20 else 90
        st = S(bs, m, dps)
        b = st.b
        # Delta = psi(pi-s)-psi(s)
        h = mp.mpf(10) ** (-(dps // 3))
        vals = []
        for zs in ("0.0001", "0.5", "1", "2", "3", "5", "8"):
            z = mp.mpf(zs)
            s = z / b
            psi_p = st.psi(PI - s)
            psi_m = st.psi(s)
            Dlt = psi_p - psi_m
            Lam = (Dlt - Dphi(s, m)) / (2 * mp.cos(s))
            pred = -mp.e ** (-2 * z * mp.sin(PI / m)) / (2 * b)
            vals.append((zs, Lam, pred))
        for zs, Lam, pred in vals:
            print("   beta=%-4s zeta=%-7s Lambda=%-16s pred=%-16s ratio=%s"
                  % (bs, zs, mp.nstr(Lam, 8), mp.nstr(pred, 8),
                     mp.nstr(Lam / pred, 6) if pred != 0 else "-"))
        guard("C")

print("\nDONE %.1f s" % (time.time() - t0))
