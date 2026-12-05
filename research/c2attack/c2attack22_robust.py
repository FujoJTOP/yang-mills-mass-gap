# C2ATTACK-22 (H): Delta_m 关于 m 单调性的稳健性补测（beta=0.1/0.05/20/40；s 靠近 pi/2；m<=12）
import time
import mpmath as mp

mp.mp.dps = 40
t0 = time.time()
pi = mp.pi
print("EST PEAK: 0.0000 GB, dps=40")


def guard(tag=""):
    if time.time() - t0 > 205:
        print("TIME GUARD", tag, "%.0fs" % (time.time() - t0))
        raise SystemExit(3)


def makeF(beta, m, nmax):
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

    def F(theta):
        st = mp.sin(theta)
        ct = mp.cos(theta)
        num = den = mp.mpf(0)
        if abs(st) < mp.mpf('1e-40'):
            for n in range(1, nmax + 1):
                chi = mp.mpf(n) if ct >= 0 else mp.mpf(((-1) ** (n + 1)) * n)
                num += A[n] * chi
                den += B[n] * chi
        else:
            for n in range(1, nmax + 1):
                chi = mp.sin(n * theta) / st
                num += A[n] * chi
                den += B[n] * chi
        return m * (1 - num / den)

    return F


def Delta(beta, m, s, nmax):
    F = makeF(beta, m, nmax)
    return F(pi - s) - F(s)


CASES = [("0.05", 200), ("0.1", 200), ("20", 700), ("40", 900)]
for beta_s, nmax in CASES:
    beta = mp.mpf(beta_s)
    for s_s, nm in [("0.3", "0.3"), ("0.8", "0.8"), ("1.3", "1.3"), ("1.5", "1.5")]:
        s = mp.mpf(s_s)
        row = []
        prev = None
        mono = "YES"
        for m in range(1, 13):
            d = Delta(beta, m, s, nmax)
            row.append(d)
            if prev is not None and d > prev * (1 + mp.mpf('1e-28')):
                mono = "NO"
            prev = d
        print("  beta=%-4s s=%-4s Delta_m(1..12): %s  单调降? %s" % (
            beta_s, nm, " ".join(mp.nstr(x, 6) for x in row), mono))
        guard(beta_s)

print("done %.1fs" % (time.time() - t0))
