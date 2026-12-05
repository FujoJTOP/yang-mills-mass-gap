# C2ATTACK-20: (c) |psi'| <= 9pi/32 = 0.8835731 — M6/face-model profile + derivative
# goal-77d839a8 · 2026-11-30
# Exact M6 formula (C2ATTACK-19 §1.2):
#   Z_m(th) = sum_n rho_n^m n^{1-m} chi_n(th),  chi_n = sin(n th)/sin th
#   F_m = m (1 - Num/Den), Num = sum_n (1/2)(rho_{n-1}+rho_{n+1}) rho_n^{m-1} n^{1-m} chi_n
#   rho_n = n I_n(beta)/I_1(beta)
# Output: profiles F_m, F_m' on theta grid; sup|F'|; sanity 9pi/32.
import time
import mpmath as mp

mp.mp.dps = 50
t0 = time.time()


def guard(tag=""):
    if time.time() - t0 > 210:
        print("TIME GUARD(%s): %.0fs" % (tag, time.time() - t0))
        raise SystemExit(3)


print("EST PEAK: 0.0000 GB (mpmath scalars only)")
print("mp.dps =", mp.mp.dps)

PI = mp.pi
TARGET = 9 * PI / 32
print("target 9pi/32 =", mp.nstr(TARGET, 20))


def makeF(beta, m, nmax):
    beta = mp.mpf(beta)
    I1 = mp.besseli(1, beta)
    rho = [mp.mpf(0)] * (nmax + 2)
    for n in range(1, nmax + 2):
        rho[n] = n * mp.besseli(n, beta) / I1
    A = [mp.mpf(0)] * (nmax + 1)   # Num coefficients
    B = [mp.mpf(0)] * (nmax + 1)   # Den coefficients
    for n in range(1, nmax + 1):
        p = rho[n] ** (m - 1) if m > 1 else mp.mpf(1)
        A[n] = mp.mpf('0.5') * (rho[n - 1] + rho[n + 1]) * p * mp.mpf(n) ** (1 - m)
        B[n] = rho[n] ** m * mp.mpf(n) ** (1 - m)

    def ND(theta):
        st = mp.sin(theta)
        ct = mp.cos(theta)
        num = mp.mpf(0)
        den = mp.mpf(0)
        dnum = mp.mpf(0)
        dden = mp.mpf(0)
        if abs(st) < mp.mpf('1e-30'):
            # theta = 0 or pi: chi_n = n or (-1)^(n+1) n, derivative chi_n' = 0
            for n in range(1, nmax + 1):
                if ct >= 0:
                    chi = mp.mpf(n)
                else:
                    chi = mp.mpf(((-1) ** (n + 1)) * n)
                num += A[n] * chi
                den += B[n] * chi
            return num, den, dnum, dden
        for n in range(1, nmax + 1):
            chi = mp.sin(n * theta) / st
            dchi = (n * mp.cos(n * theta) * st - mp.sin(n * theta) * ct) / (st * st)
            num += A[n] * chi
            den += B[n] * chi
            dnum += A[n] * dchi
            dden += B[n] * dchi
        return num, den, dnum, dden

    def F(theta):
        num, den, _, _ = ND(theta)
        return m * (1 - num / den)

    def dF(theta):
        num, den, dnum, dden = ND(theta)
        return -m * (dnum * den - num * dden) / (den * den)

    return F, dF


print("\n== M6 (face) profiles, b=2 -> m=4 ==")
print("columns: beta | theta | F | F' | g=sup|F'|")
for beta_s, m, nmax in [("0.1", 4, 240), ("1", 4, 260), ("2.3", 4, 280),
                        ("10", 4, 420), ("20", 4, 600), ("50", 4, 900)]:
    F, dF = makeF(beta_s, m, nmax)
    sup = mp.mpf(0)
    arg = mp.mpf(0)
    rows = []
    NG = 25
    for k in range(NG + 1):
        th = PI * mp.mpf(k) / NG
        v = F(th)
        d = dF(th)
        if abs(d) > sup:
            sup, arg = abs(d), th
        rows.append((th, v, d))
        guard(beta_s)
    print("\n-- beta=%s m=%d nmax=%d  sup|F'|= %s  at theta= %s  (target %s) --" %
          (beta_s, m, nmax, mp.nstr(sup, 16), mp.nstr(arg, 8), mp.nstr(TARGET, 12)))
    for th, v, d in rows:
        print("  th=%6.4f  F=%14.10f  F'=%14.10f" % (th, v, d))
    # fine scan near the sup for each beta (interior maximum check)
    best = sup
    bestt = arg
    for k in range(1, 400):
        th = arg - mp.mpf('0.3') + mp.mpf('0.6') * k / 400
        if th < 0 or th > PI:
            continue
        d = abs(dF(th))
        if d > best:
            best, bestt = d, th
    print("  fine-scan sup=%s at th=%s  margin=1-sup/target=%s" %
          (mp.nstr(best, 16), mp.nstr(bestt, 10), mp.nstr(1 - best / TARGET, 8)))

print("\n== M6 b=3 -> m=9 (same formula), beta=10 ==")
F, dF = makeF("10", 9, 500)
sup = mp.mpf(0)
arg = mp.mpf(0)
for k in range(0, 41):
    th = PI * mp.mpf(k) / 40
    d = abs(dF(th))
    if d > sup:
        sup, arg = d, th
print("m=9 beta=10: sup|F'|=%s at th=%s (target %s)" % (mp.nstr(sup, 14), mp.nstr(arg, 8), mp.nstr(TARGET, 10)))

print("\ndone %.1fs" % (time.time() - t0))
