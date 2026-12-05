# -*- coding: utf-8 -*-
# C2ATTACK-41: verify (S)_{m=2} identity  Q(p_n)=Var_{nu_n}(t),
#   p_{n+1}-p_n-1/beta = p_{n+1}*Var,  roots P_+,  h_n monotone for general m.
# EST PEAK: < 0.05 GB (scalar mpmath only; no arrays)
import time
import mpmath as mp

t0 = time.time()
def guard():
    if time.time() - t0 > 170.0:
        print("TIME GUARD: aborting at %.0fs" % (time.time() - t0))
        raise SystemExit(3)

mp.mp.dps = 60
BETAS = [mp.mpf('0.1'), mp.mpf('1'), mp.mpf('2.3'), mp.mpf('10'),
         mp.mpf('50'), mp.mpf('200'), mp.mpf('1000')]

def Ib(n, b):
    return mp.besseli(n, b)

def pfun(n, b):
    return Ib(n - 1, b) / Ib(n, b)

def logI2(n, b):
    # (log I_n)'' = I_n''/I_n - (I_n'/I_n)^2
    In = Ib(n, b)
    Ipm = (Ib(n - 1, b) + Ib(n + 1, b)) / 2
    Ipp = (Ib(abs(n - 2), b) + 2 * In + Ib(n + 2, b)) / 4
    return Ipp / In - (Ipm / In) ** 2

def varfun(n, b):
    # Var_{nu_n}(t) = (log Z_n)'' = (log I_n)'' + n/beta^2
    return logI2(n, b) + n / b ** 2

def Qfun(p, n, b):
    return 1 - p ** 2 + (2 * n / b) * p - p / b + 2 * n / b ** 2

print("=== [1] exact-identity residuals ===")
r1 = r2 = r3 = mp.mpf(0)
for b in BETAS:
    for n in [1, 2, 3, 5, 10, 20, 50]:
        guard()
        pn = pfun(n, b)
        pn1 = pfun(n + 1, b)
        Q = Qfun(pn, n, b)
        V = varfun(n, b)
        r1 = max(r1, abs(Q - V))
        r2 = max(r2, abs((pn1 - pn - 1 / b) - pn1 * V))
        r3 = max(r3, abs(Q - (pn - 2 * n / b) * (pn1 - pn - 1 / b)))
print("max |Q(p_n) - Var|                 = %s" % mp.nstr(r1, 8))
print("max |(p_{n+1}-p_n-1/b) - p_{n+1}Var| = %s" % mp.nstr(r2, 8))
print("max |Q - (p_n-2n/b)(p_{n+1}-p_n-1/b)| = %s" % mp.nstr(r3, 8))

print("=== [2] min over n in [1,50] of Q(p_n) (=Var) ===")
print("%8s %22s %6s %22s %6s" % ("beta", "min Q", "argn", "min(p_n-2n/b)", "argn"))
for b in BETAS:
    best = None; arg = 0; bestd = None; argd = 0
    for n in range(1, 51):
        guard()
        pn = pfun(n, b)
        v = Qfun(pn, n, b)
        d = pn - 2 * n / b
        if best is None or v < best:
            best, arg = v, n
        if bestd is None or d < bestd:
            bestd, argd = d, n
    print("%8s %22s %6d %22s %6d" % (b, mp.nstr(best, 10), arg, mp.nstr(bestd, 10), argd))

print("=== [3] roots: P_minus < 0 < p_n < P_plus ===")
for b in BETAS:
    worstP = None; argP = 0; maxPm = None; argPm = 0
    for n in range(1, 51):
        guard()
        s = mp.sqrt(1 + ((n + mp.mpf(1) / 2) / b) ** 2)
        Pp = (n - mp.mpf(1) / 2) / b + s
        Pm = (n - mp.mpf(1) / 2) / b - s
        pn = pfun(n, b)
        m = Pp - pn
        if worstP is None or m < worstP:
            worstP, argP = m, n
        if maxPm is None or Pm > maxPm:
            maxPm, argPm = Pm, n
    print("beta=%8s  min(P_+ - p_n)=%s at n=%d   max P_-=%s" %
          (b, mp.nstr(worstP, 10), argP, mp.nstr(maxPm, 6)))

print("=== [4] sharp asymptotics check (large beta) ===")
for b in [mp.mpf('50'), mp.mpf('200'), mp.mpf('1000')]:
    for n in [1, 2]:
        guard()
        pn = pfun(n, b); pn1 = pfun(n + 1, b)
        gap = pn1 - pn - 1 / b
        print("beta=%s n=%d  gap=%s   gap*beta^2=%s   (2n+1)/2=%s" %
              (b, n, mp.nstr(gap, 10), mp.nstr(gap * b ** 2, 8), mp.mpf(2 * n + 1) / 2))

def ratios_miller(b, nmax):
    keep = max(200, int(3 * b))
    N = nmax + keep
    r = mp.mpf(0)
    rs = [mp.mpf(0)] * (N + 2)
    for n in range(N, 0, -1):
        r = 1 / (2 * n / b + r)
        rs[n] = r
    return rs

print("=== [5] Miller validation (beta=1000, n=1,2,5 vs besseli) ===")
rs = ratios_miller(mp.mpf('1000'), 20)
for n in [1, 2, 5]:
    guard()
    print("n=%d  r_miller=%s  r_bessel=%s" % (n, mp.nstr(rs[n], 20), mp.nstr(1 / pfun(n, mp.mpf('1000')), 20)))

print("=== [6] h_n monotone in n, all m (Miller + besseli cross-check) ===")
MS = [2, 3, 4, 5, 10, 20, 50]
for b in BETAS:
    nmax = 150 if b <= 50 else 200
    rs = ratios_miller(b, nmax)
    # cross-check Milller vs besseli at n=1,2,3
    cc = mp.mpf(0)
    for n in [1, 2, 3]:
        cc = max(cc, abs(rs[n] - 1 / pfun(n, b)))
    line = "beta=%8s  miller-bessel(max n<=3)=%s" % (b, mp.nstr(cc, 4))
    for m in MS:
        worst = None; argw = 0; zero = 0
        for n in range(1, nmax):
            pn = 1 / rs[n]; qn = rs[n + 1]
            pn1 = 1 / rs[n + 1]; qn1 = rs[n + 2]
            h1 = (pn1 ** m - qn1 ** m) / (pn1 - qn1)
            h0 = (pn ** m - qn ** m) / (pn - qn)
            d = h1 - h0
            if d < 0:
                zero += 1
            if worst is None or d < worst:
                worst, argw = d, n
        line += "  m=%d:neg=%d,min=%s@%d" % (m, zero, mp.nstr(worst, 6), argw)
    print(line)

print("=== [7] f_m partial derivative check: f_m(L,c) increasing in c on L>c>0 ===")
def fm(L, c, m):
    s = mp.mpf(0)
    for k in range(m):
        s += (L + c) ** k * (L - c) ** (m - 1 - k)
    return s

bad = 0
for m in [2, 3, 4, 5, 10, 20]:
    for (L, c) in [(mp.mpf('2'), mp.mpf('0.1')), (mp.mpf('1.0'), mp.mpf('0.99')),
                   (mp.mpf('0.5'), mp.mpf('0.49')), (mp.mpf('10'), mp.mpf('3')),
                   (mp.mpf('1.24'), mp.mpf('2.0'))]:  # last: L<c, only sanity
        guard()
        d = fm(L, c + mp.mpf('1e-12'), m) - fm(L, c, m)
        if d < 0:
            bad += 1
print("f_m increasing-in-c violations (first 4 rows have L>c): %d / 30" % bad)

print("=== [8] direct (S) check from besseli at small n, all m ===")
for b in BETAS:
    line = "beta=%8s" % b
    for m in MS:
        bad = 0
        for n in range(1, 9):
            guard()
            pn = pfun(n, b); qn = pfun(n, b) - 2 * n / b
            pn1 = pfun(n + 1, b); qn1 = pfun(n + 1, b) - 2 * (n + 1) / b
            h0 = (pn ** m - qn ** m) / (pn - qn)
            h1 = (pn1 ** m - qn1 ** m) / (pn1 - qn1)
            if h1 - h0 < 0:
                bad += 1
        line += " m%d:%d" % (m, bad)
    print(line)

print("ELAPSED %.1f s" % (time.time() - t0))
