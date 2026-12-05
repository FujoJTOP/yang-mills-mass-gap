# c2attack24_final.py -- C2ATTACK-24 final numbers:
#   (a) m=4 high-beta scan of sup F' (approach to sin(pi/m) from below)
#   (b) min F' (positivity) and pointwise violation window at beta=10
#   (c) m=2 exact: H(x)=(xR)' max  (sufficient condition H<=2)
#   (d) sup-vs-beta monotonicity probe
import time
import mpmath as mp

mp.mp.dps = 80
t0 = time.time()
print("EST PEAK: 0.0008 GB")
PI = mp.pi


def guard(tag=""):
    if time.time() - t0 > 210:
        print("TIME GUARD(%s) %.0fs" % (tag, time.time() - t0))
        raise SystemExit(3)


def coeffs(beta, m, nmax):
    I1 = mp.besseli(1, beta)
    r = [mp.mpf(0)] * (nmax + 2)
    for n in range(1, nmax + 2):
        r[n] = n * mp.besseli(n, beta) / I1
    A = [mp.mpf(0)] * (nmax + 1)
    B = [mp.mpf(0)] * (nmax + 1)
    for n in range(1, nmax + 1):
        p = r[n] ** (m - 1)
        A[n] = mp.mpf('0.5') * (r[n - 1] + r[n + 1]) * p * mp.mpf(n) ** (1 - m)
        B[n] = r[n] ** m * mp.mpf(n) ** (1 - m)
    return A, B


def FdF(theta, A, B, m, nmax):
    st = mp.sin(theta); ct = mp.cos(theta)
    num = mp.mpf(0); den = mp.mpf(0); dnum = mp.mpf(0); dden = mp.mpf(0)
    if abs(st) < mp.mpf('1e-55'):
        for n in range(1, nmax + 1):
            chi = mp.mpf(n) if ct >= 0 else mp.mpf(((-1) ** (n + 1)) * n)
            num += A[n] * chi; den += B[n] * chi
        return m * (1 - num / den), mp.mpf(0)
    for n in range(1, nmax + 1):
        stn = mp.sin(n * theta); ctn = mp.cos(n * theta)
        chi = stn / st
        dchi = (n * ctn * st - stn * ct) / (st * st)
        num += A[n] * chi; den += B[n] * chi
        dnum += A[n] * dchi; dden += B[n] * dchi
    F = m * (1 - num / den)
    dF = -m * (dnum * den - num * dden) / (den * den)
    return F, dF


print("=== (a,b) m=4 high-beta scan ===")
m = 4
target = mp.sin(PI / m)
print("target sin(pi/4) =", mp.nstr(target, 16))
print(" beta   nmax   sup F'                argmax     margin 1-sup/tgt   min F'         Dmax=F'-sin(th/4)")
for bs in ["2.3", "5", "7", "10", "15", "20", "30", "40", "60", "80"]:
    beta = mp.mpf(bs)
    nmax = int(100 + 18 * float(mp.sqrt(beta)))
    A, B = coeffs(beta, m, nmax)
    sup = mp.mpf(0); arg = mp.mpf(0); mn = mp.inf; dmax = mp.mpf(-1e9); darg = mp.mpf(0)
    NG = 80
    for k in range(1, NG):
        th = PI * mp.mpf(k) / NG
        _, d = FdF(th, A, B, m, nmax)
        if d > sup:
            sup, arg = d, th
        if d < mn:
            mn = d
        dv = d - mp.sin(th / m)
        if dv > dmax:
            dmax, darg = dv, th
    lo = arg - PI / NG; hi = arg + PI / NG
    for k in range(1, 21):
        th = lo + (hi - lo) * mp.mpf(k) / 21
        _, d = FdF(th, A, B, m, nmax)
        if d > sup:
            sup, arg = d, th
    # endpoint
    _, dpi = FdF(PI, A, B, m, nmax)
    print("  %-5s  %-5d  %-20s  %-9s  %-14s  %-14s  %s at %s" % (
        bs, nmax, mp.nstr(sup, 16), mp.nstr(arg, 7), mp.nstr(1 - sup / target, 5),
        mp.nstr(mn, 10), mp.nstr(dmax, 9), mp.nstr(darg, 6)))
    guard("hi")

print("\n=== (b2) violation window at beta=10, m=4 ===")
beta = mp.mpf(10); A, B = coeffs(beta, 4, 260)
for ts in ["1.6", "1.8", "2.0", "2.1", "2.2", "2.4", "2.6", "2.8", "3.0", "3.14"]:
    th = mp.mpf(ts) if ts != "3.14" else PI
    F, d = FdF(th, A, B, 4, 260)
    print("  th=%-5s F=%-14s F'=%-14s sin(th/4)=%-12s diff=%s" % (
        ts, mp.nstr(F, 10), mp.nstr(d, 12), mp.nstr(mp.sin(th / 4), 12), mp.nstr(d - mp.sin(th / 4), 8)))

print("\n=== (c) m=2 exact: H(x) = (x R(x))' max on x-grid (need H<=2) ===")
hmax = mp.mpf(-1e9); harg = mp.mpf(0)
for k in range(1, 401):
    x = mp.mpf('0.025') * k
    R = 2 * mp.diff(lambda z: mp.besseli(1, z), x) / mp.besseli(1, x)
    Rp = mp.diff(lambda z: 2 * mp.diff(lambda w: mp.besseli(1, w), z) / mp.besseli(1, z), x)
    H = R + x * Rp
    if H > hmax:
        hmax, harg = H, x
print("  max_{x<=10} H = %s at x=%s  (2-H=%s)" % (mp.nstr(hmax, 16), mp.nstr(harg, 6), mp.nstr(2 - hmax, 8)))
# large-x check
for xs in ["20", "50", "100"]:
    x = mp.mpf(xs)
    R = 2 * mp.diff(lambda z: mp.besseli(1, z), x) / mp.besseli(1, x)
    Rp = mp.diff(lambda z: 2 * mp.diff(lambda w: mp.besseli(1, w), z) / mp.besseli(1, z), x)
    print("  x=%-4s H=%s " % (xs, mp.nstr(R + x * Rp, 14)))

print("\n=== (d) m=4 sup F' vs beta (monotone probe) ===")
prev = mp.mpf(-1)
for bs in ["0.1", "0.5", "1", "2.3", "4", "6", "8", "10", "14", "20"]:
    beta = mp.mpf(bs); nmax = int(100 + 18 * float(mp.sqrt(beta)))
    A, B = coeffs(beta, 4, nmax)
    sup = mp.mpf(0); arg = mp.mpf(0)
    for k in range(1, 61):
        th = PI * mp.mpf(k) / 60
        _, d = FdF(th, A, B, 4, nmax)
        if d > sup:
            sup, arg = d, th
    print("  beta=%-4s sup=%-16s arg=%-8s  d(sup)=%s" % (
        bs, mp.nstr(sup, 12), mp.nstr(arg, 6), mp.nstr(sup - prev, 4) if prev > 0 else "---"))
    prev = sup
    guard("mono")
print("\ndone %.1fs" % (time.time() - t0))
