# c2attack33_gpp.py -- machine check of the exact s=0 identity
#   R(0) = |g''(pi)| / |g''(0)| = sum n^2 Ihat^m (-1)^(n+1) / sum n^2 Ihat^m
#   Delta(0) = -d/dbeta log R(0) = psi(pi) - psi(0)
import time
import mpmath as mp

PI = mp.pi
t0 = time.time()
print("EST PEAK: 0.0000 GB (mpmath scalars)")


def data(beta, m, dps):
    mp.mp.dps = dps
    b = mp.mpf(beta)
    NM = int(1.6 * float(beta)) + 90
    e = mp.e ** (-b)
    ih = [mp.besseli(n, b) * e for n in range(NM + 2)]
    i1 = ih[1]
    r = [mp.mpf(0)] + [ih[n] / i1 for n in range(1, NM + 1)]
    rho = [mp.mpf(0)] + [(ih[n + 1] - ih[n] * (1 - mp.mpf(n) / b)) / i1
                         for n in range(1, NM + 1)]
    rp = [r[n] ** (m - 1) for n in range(NM + 1)]
    rq = [r[n] ** m for n in range(NM + 1)]
    w2 = [mp.mpf(n) ** 2 for n in range(NM + 1)]
    alt = [mp.mpf(n) ** 2 * mp.mpf((-1) ** (n + 1)) for n in range(NM + 1)]

    def psi(th):
        s1 = mp.mpf(0)
        s2 = mp.mpf(0)
        if th == 0:
            for n in range(1, NM + 1):
                w = w2[n]
                s1 += w * rp[n] * rho[n]
                s2 += w * rq[n]
        elif th == PI:
            for n in range(1, NM + 1):
                w = alt[n]
                s1 += w * rp[n] * rho[n]
                s2 += w * rq[n]
        else:
            for n in range(1, NM + 1):
                w = mp.mpf(n) * mp.sin(n * th)
                s1 += w * rp[n] * rho[n]
                s2 += w * rq[n]
        return m / b - m * s1 / s2

    # |g''(pi)|/|g''(0)| with Ihat (e^{-m beta} cancels in ratio)
    s_alt = sum(alt[n] * rq[n] for n in range(1, NM + 1))
    s_pl = sum(w2[n] * rq[n] for n in range(1, NM + 1))
    R0 = s_alt / s_pl
    return psi, R0


print("\n=== check: Delta(0) vs -d/dbeta log R(0), R(0)=|g''(pi)|/|g''(0)| ===")
for m in (4, 9):
    for bs in ("10", "20", "50"):
        h = mp.mpf("1e-6")
        dp = 130 if float(bs) <= 20 else 170
        psiC, R0 = data(bs, m, dp)
        D0 = psiC(PI) - psiC(0)
        psip, R0p = data(str(mp.mpf(bs) + h), m, dp)
        psim, R0m = data(str(mp.mpf(bs) - h), m, dp)
        dlog = -(mp.log(R0p) - mp.log(R0m)) / (2 * h)
        print("  m=%d beta=%-3s  Delta(0)=%-16s  -dlogR=%-16s  diff=%s  R0=%s" % (
            m, bs, mp.nstr(D0, 12), mp.nstr(dlog, 12), mp.nstr(D0 - dlog, 6), mp.nstr(R0, 6)))
print("\ndone %.1fs" % (time.time() - t0))
