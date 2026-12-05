# c2attack24_table.py -- C2ATTACK-24: sup_theta |F_beta'(theta)| <= sin(pi/b^2) on M6.
#
# M6 (C2ATTACK-19 §1.2): m = b^2 iid plaquettes U_1..U_m with density
#   nu_beta(U) ~ e^{-beta(1-cos eps(U))} dU, conditioned on prod_p U_p = V_theta.
#   Z_m(theta) = sum_n rho_n^m n^{1-m} chi_n(theta), rho_n = n I_n(beta)/I_1(beta)
#   F_m = m (1 - Num/Den), Num = sum_n (1/2)(rho_{n-1}+rho_{n+1}) rho_n^{m-1} n^{1-m} chi_n
#   F_m = -d/dbeta log Z_m.
# Checks:
#   (1) m=2 closed form  F_2 = 2 + 1/beta - c R(2 beta c),  c=cos(theta/2), R=2I1'/I1
#       and H(x) = (xR)' <= 2  (would give F_2' <= sin(theta/2))
#   (2) table beta x m of sup|F'| vs sin(pi/m); Dmax = max_theta [F'(theta) - sin(theta/m)]
#   (3) pointwise beta-monotonicity probe: F'(theta) at beta list, fixed theta
# AGENTS.md 7.1 EST PEAK; guard.
import time
import mpmath as mp

mp.mp.dps = 50
t0 = time.time()
print("EST PEAK: 0.0008 GB (mpmath scalars, nmax<=700)")


def guard(tag=""):
    if time.time() - t0 > 200:
        print("TIME GUARD(%s) at %.0fs" % (tag, time.time() - t0))
        raise SystemExit(3)


PI = mp.pi


def coeffs(beta, m, nmax):
    I1 = mp.besseli(1, beta)
    r = [mp.mpf(0)] * (nmax + 2)
    for n in range(1, nmax + 2):
        r[n] = n * mp.besseli(n, beta) / I1
    A = [mp.mpf(0)] * (nmax + 1)
    B = [mp.mpf(0)] * (nmax + 1)
    for n in range(1, nmax + 1):
        p = r[n] ** (m - 1) if m > 1 else mp.mpf(1)
        A[n] = mp.mpf('0.5') * (r[n - 1] + r[n + 1]) * p * mp.mpf(n) ** (1 - m)
        B[n] = r[n] ** m * mp.mpf(n) ** (1 - m)
    return A, B


def ND(theta, A, B, nmax):
    st = mp.sin(theta); ct = mp.cos(theta)
    num = mp.mpf(0); den = mp.mpf(0); dnum = mp.mpf(0); dden = mp.mpf(0)
    if abs(st) < mp.mpf('1e-40'):
        for n in range(1, nmax + 1):
            chi = mp.mpf(n) if ct >= 0 else mp.mpf(((-1) ** (n + 1)) * n)
            num += A[n] * chi; den += B[n] * chi
        return num, den, dnum, dden
    for n in range(1, nmax + 1):
        stn = mp.sin(n * theta); ctn = mp.cos(n * theta)
        chi = stn / st
        dchi = (n * ctn * st - stn * ct) / (st * st)
        num += A[n] * chi; den += B[n] * chi
        dnum += A[n] * dchi; dden += B[n] * dchi
    return num, den, dnum, dden


def FdF(theta, A, B, m, nmax):
    num, den, dnum, dden = ND(theta, A, B, nmax)
    F = m * (1 - num / den)
    dF = -m * (dnum * den - num * dden) / (den * den)
    return F, dF


print("\n=== (1) m=2 closed form vs character sum ===")
print("F2_closed = 2 + 1/beta - c*R(2 beta c), c=cos(theta/2), R=2 I1'/I1")
for bs in ["0.1", "1", "5", "20"]:
    beta = mp.mpf(bs)
    A, B = coeffs(beta, 2, int(80 + 16 * mp.sqrt(beta)))
    for ts in ["0.3", "1.2", "2.4", "3.0"]:
        th = mp.mpf(ts); c = mp.cos(th / 2); x = 2 * beta * c
        R = 2 * mp.diff(lambda z: mp.besseli(1, z), x) / mp.besseli(1, x)
        Fc = 2 + 1 / beta - c * R
        Fs, _ = FdF(th, A, B, 2, len(B) - 1)
        print("  beta=%-4s th=%-4s  series=%-16s closed=%-16s reldiff=%s" % (
            bs, ts, mp.nstr(Fs, 12), mp.nstr(Fc, 12),
            mp.nstr((Fs - Fc) / Fs, 4)))
    guard("m2")

print("\n=== (1b) H(x) = (x R(x))' on a grid (m=2 sufficient condition H<=2) ===")
hmax = mp.mpf(-1e9); harg = mp.mpf(0)
for k in range(1, 121):
    x = mp.mpf('0.02') * k
    R = 2 * mp.diff(lambda z: mp.besseli(1, z), x) / mp.besseli(1, x)
    Rp = mp.diff(lambda z: 2 * mp.diff(lambda w: mp.besseli(1, w), z) / mp.besseli(1, z), x)
    H = R + x * Rp
    if H > hmax:
        hmax, harg = H, x
print("  max H = %s at x = %s   (need <= 2)" % (mp.nstr(hmax, 20), mp.nstr(harg, 8)))
for xs in ["0.05", "0.5", "1", "2", "5", "10", "30"]:
    x = mp.mpf(xs)
    R = 2 * mp.diff(lambda z: mp.besseli(1, z), x) / mp.besseli(1, x)
    Rp = mp.diff(lambda z: 2 * mp.diff(lambda w: mp.besseli(1, w), z) / mp.besseli(1, z), x)
    print("  x=%-5s R=%-14s H=%-14s 2-H=%s" % (xs, mp.nstr(R, 12), mp.nstr(R + x * Rp, 12), mp.nstr(2 - (R + x * Rp), 6)))
guard("H")

print("\n=== (2) M6 table: sup_theta |F_m'| vs sin(pi/m) ===")
BETAS = ["0.01", "0.1", "0.5", "1", "2.3", "5", "10", "20", "40"]
for b in (2, 3, 4):
    m = b * b
    target = mp.sin(PI / m)
    print("\n-- b=%d  m=%d   target sin(pi/%d) = %s --" % (b, m, m, mp.nstr(target, 12)))
    print("   beta    nmax   sup|F'|                argmax      margin(1-sup/target)  Dmax=F'-sin(th/m)")
    for bs in BETAS:
        beta = mp.mpf(bs)
        nmax = int(90 + 16 * float(mp.sqrt(beta)))
        A, B = coeffs(beta, m, nmax)
        sup = mp.mpf(0); arg = mp.mpf(0); dmax = mp.mpf(-1e9); darg = mp.mpf(0)
        NG = 60
        vals = []
        for k in range(1, NG):  # interior grid; endpoints separately
            th = PI * mp.mpf(k) / NG
            _, d = FdF(th, A, B, m, nmax)
            vals.append((th, d))
            if d > sup:
                sup, arg = d, th
            dv = d - mp.sin(th / m)
            if dv > dmax:
                dmax, darg = dv, th
        # endpoints
        for th in (mp.mpf(0), PI):
            _, d = FdF(th, A, B, m, nmax)
            if d > sup:
                sup, arg = d, th
        # refine interior max
        lo = arg - PI / NG; hi = arg + PI / NG
        for k in range(1, 25):
            th = lo + (hi - lo) * mp.mpf(k) / 25
            if th <= 0 or th >= PI:
                continue
            _, d = FdF(th, A, B, m, nmax)
            if d > sup:
                sup, arg = d, th
            dv = d - mp.sin(th / m)
            if dv > dmax:
                dmax, darg = dv, th
        print("  %-6s  %-5d  %-21s  %-10s  %-20s  %s at %s" % (
            bs, nmax, mp.nstr(sup, 16), mp.nstr(arg, 8),
            mp.nstr(1 - sup / target, 6), mp.nstr(dmax, 8), mp.nstr(darg, 6)))
        guard("tab")

print("\n=== (3) beta-monotonicity probe: F'(theta) vs beta (m=4,9) ===")
for b in (2, 3):
    m = b * b
    for ts in ["0.5", "1.5", "2.5"]:
        th = mp.mpf(ts)
        row = []
        for bs in ["0.5", "2.3", "10", "20", "40"]:
            beta = mp.mpf(bs)
            nmax = int(90 + 16 * float(mp.sqrt(beta)))
            A, B = coeffs(beta, m, nmax)
            _, d = FdF(th, A, B, m, nmax)
            row.append((bs, d))
        print("  m=%-2d th=%-4s  " % (m, ts) + "  ".join("%s:%s" % (s, mp.nstr(d, 8)) for s, d in row))
        guard("mono")

print("\ndone %.1fs" % (time.time() - t0))
