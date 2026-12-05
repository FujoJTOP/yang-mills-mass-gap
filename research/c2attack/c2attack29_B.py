# c2attack29_B.py -- C2ATTACK-29: extract the 1/beta coefficient B(t) of log(-g_m'(t))
#   -g_m'(t) = sum_n n Ihat_n^m sin(n t) * 2 e^{m beta}    (Ihat = e^{-beta} I)
#   template: log(-g') = m*beta + beta*m*cos(t/m) + log(beta) + log sin(t/m)
#                        - (m-1)/2 * log(beta cos(t/m)) + B(t)/beta + O(beta^-2)
#   predicted B(t) = (m-1)(m-5)/(8 m c) + (m-1)(m-2)/(12 m c^3) * sin(t/m),  c=cos(t/m)
import time
import mpmath as mp

mp.mp.dps = 60
t0 = time.time()
PI = mp.pi
print("EST PEAK: 0.0000 GB (mpmath scalars)")


def guard(tag=""):
    if time.time() - t0 > 190:
        print("TIME GUARD(%s) at %.0fs" % (tag, time.time() - t0))
        raise SystemExit(3)


def ihat(beta, NM):
    e = mp.e ** (-beta)
    return [mp.besseli(n, beta) * e for n in range(NM + 2)]


def Sfun(t, ih, m, NM):
    tot = mp.mpf(0)
    for n in range(1, NM + 1):
        tot += mp.mpf(n) * ih[n] ** m * mp.sin(n * t)
    return tot


def Bnum(t, ih, m, beta, NM):
    S = Sfun(t, ih, m, NM)
    c = mp.cos(t / m)
    return beta * (mp.log(S) - beta * m * c - mp.log(beta)
                   + mp.mpf(m - 1) / 2 * mp.log(beta * c) - mp.log(mp.sin(t / m)))


def Bform(t, m):
    c = mp.cos(t / m)
    s = mp.sin(t / m)
    return (mp.mpf(m - 1) * (m - 5) / (8 * m * c)
            + mp.mpf(m - 1) * (m - 2) / (12 * m * c ** 3) * s)


def nmax_for(beta):
    return int(3.0 * float(beta)) + 60


print("\n== (B1) B_num(t) vs B_form(t) + const   [const must be t-independent] ==")
for m in (4, 9):
    for bs in ("50", "100", "200"):
        beta = mp.mpf(bs)
        NM = nmax_for(beta)
        ih = ihat(beta, NM)
        print("   -- m=%d beta=%s --" % (m, bs))
        base = None
        for ts in ("0.3", "0.8", "1.3", "1.9", "2.5", "3.0"):
            t = mp.mpf(ts)
            if t >= PI:
                continue
            bn = Bnum(t, ih, m, beta, NM)
            bf = Bform(t, m)
            if base is None:
                base = bn - bf
            print("      t=%-4s  Bnum=%-20s  Bform=%-20s  diff-const=%s" % (
                ts, mp.nstr(bn, 14), mp.nstr(bf, 14), mp.nstr(bn - bf - base, 6)))
        guard("B1")

print("\n== (B2) beta^2*(Delta-Delta_phi) vs B(pi-s)-B(s) ==")
for m in (4, 9, 16):
    for bs in ("50", "100"):
        beta = mp.mpf(bs)
        NM = nmax_for(beta)
        ih = ihat(beta, NM)

        def psi(th):
            s1 = mp.mpf(0)
            s2 = mp.mpf(0)
            for n in range(1, NM + 1):
                c_ = ih[n] ** (m - 1)
                dip = ih[n + 1] - ih[n] * (1 - mp.mpf(n) / beta)
                w = mp.mpf(n) * mp.sin(n * th)
                s1 += w * c_ * dip
                s2 += w * ih[n] ** m
            return m / beta - m * s1 / s2

        Dphi = lambda s: 2 * m * mp.sin(PI / (2 * m)) * mp.sin((PI / 2 - s) / m)
        print("   -- m=%d beta=%s --" % (m, bs))
        for ss in ("0.3", "0.8", "1.2", "1.5708"):
            s = mp.mpf(ss)
            dl = psi(PI - s) - psi(s)
            ex = dl - Dphi(s)
            pred = (Bform(PI - s, m) - Bform(s, m)) / beta ** 2
            print("      s=%-7s  b^2*excess=%-16s  Bdiff=%-16s  ratio=%s" % (
                ss, mp.nstr(beta ** 2 * ex, 10), mp.nstr(Bform(PI - s, m) - Bform(s, m), 10),
                mp.nstr((beta ** 2 * ex) / (Bform(PI - s, m) - Bform(s, m)), 6) if abs(Bform(PI - s, m) - Bform(s, m)) > 1e-30 else "inf"))
        guard("B2")

print("\ndone %.1fs" % (time.time() - t0))
