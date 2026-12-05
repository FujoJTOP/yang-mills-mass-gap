# c2attack24_u1.py -- C2ATTACK-24: U(1) comparison model for sup F' <= sin(pi/m).
# p(phi) ~ e^{-beta(1-cos phi)} on the circle; phat_k = I_k(beta)/I_0(beta).
# Z_m(th) = sum_k phat_k^m e^{i k th};  N = sum_k (1/2)(phat_{k-1}+phat_{k+1}) phat_k^{m-1} e^{i k th}
# F_ab = m (1 - N/Z).  (Same algebraic structure as M6 with rho_n -> phat_k, chi_n -> e^{ik th}.)
import time
import mpmath as mp

mp.mp.dps = 50
t0 = time.time()
print("EST PEAK: 0.0005 GB")


def guard(tag=""):
    if time.time() - t0 > 200:
        print("TIME GUARD(%s) %.0fs" % (tag, time.time() - t0))
        raise SystemExit(3)


PI = mp.pi


def coeffs(beta, m, kmax):
    I0 = mp.besseli(0, beta)
    p = [mp.mpf(0)] * (2 * kmax + 1)
    for k in range(-kmax, kmax + 1):
        p[k + kmax] = mp.besseli(abs(k), beta) / I0
    A = [mp.mpf(0)] * (2 * kmax + 1)  # Num, index k+kmax
    B = [mp.mpf(0)] * (2 * kmax + 1)  # Den
    for k in range(-kmax, kmax + 1):
        pk = p[k + kmax]
        pm1 = p[k - 1 + kmax] if -kmax <= k - 1 <= kmax else mp.mpf(0)
        pp1 = p[k + 1 + kmax] if -kmax <= k + 1 <= kmax else mp.mpf(0)
        B[k + kmax] = pk ** m
        A[k + kmax] = mp.mpf('0.5') * (pm1 + pp1) * (pk ** (m - 1))
    return A, B, kmax


def FdF(theta, A, B, m, kmax):
    num = mp.mpf(0); den = mp.mpf(0); dnum = mp.mpf(0); dden = mp.mpf(0)
    for k in range(-kmax, kmax + 1):
        idx = k + kmax
        e = mp.e ** (1j * k * theta)
        de = 1j * k * e
        num += A[idx] * e; den += B[idx] * e
        dnum += A[idx] * de; dden += B[idx] * de
    num = mp.re(num); den = mp.re(den); dnum = mp.re(dnum); dden = mp.re(dden)
    F = m * (1 - num / den)
    dF = -m * (dnum * den - num * dden) / (den * den)
    return F, dF


print("theta-grid sup of U(1) model F_ab' vs sin(pi/m)")
for m in (2, 4, 9, 16):
    tgt = mp.sin(PI / m)
    print("\n-- m=%d  target sin(pi/m)=%s --" % (m, mp.nstr(tgt, 12)))
    for bs in ["0.1", "1", "2.3", "5", "10", "20", "40"]:
        beta = mp.mpf(bs)
        kmax = int(120 + 28 * float(mp.sqrt(beta)))
        A, B, K = coeffs(beta, m, kmax)
        sup = mp.mpf(0); arg = mp.mpf(0); dmax = mp.mpf(-1e9)
        for j in range(1, 60):
            th = PI * mp.mpf(j) / 60
            _, d = FdF(th, A, B, m, K)
            d = mp.mpf(d)
            if d > sup:
                sup, arg = d, th
            dv = d - mp.sin(th / m)
            if dv > dmax:
                dmax = dv
        print("  beta=%-4s  sup=%-18s arg=%-8s  margin=%-9s  Dmax=%s" % (
            bs, mp.nstr(sup, 14), mp.nstr(arg, 6), mp.nstr(1 - sup / tgt, 6), mp.nstr(dmax, 7)))
        guard()

print("\ndone %.1fs" % (time.time() - t0))
