# C2ATTACK-21 高强度段：beta=15/20/30 的 (P) 酸测 + NMAX 收敛
import time
import mpmath as mp

mp.mp.dps = 80
t0 = time.time()
pi = mp.pi
print("EST PEAK: 0.0000 GB, dps=80")


def guard(tag=""):
    if time.time() - t0 > 200:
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
        num = mp.mpf(0)
        den = mp.mpf(0)
        if abs(st) < mp.mpf('1e-60'):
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


print("== convergence at beta=20,30 ==")
for beta_s, nmax_list in [("20", [400, 700]), ("30", [500, 900, 1300])]:
    beta = mp.mpf(beta_s)
    for th in [mp.mpf('3') * pi / 4, mp.mpf('2.0')]:
        vals = []
        for nmax in nmax_list:
            F = makeF(beta, 4, nmax)
            vals.append(F(th))
        print("beta=%s theta=%s  F=%s" % (beta_s, mp.nstr(th, 6), " | ".join(mp.nstr(v, 20) for v in vals)))

print("\n== (P) scan beta=15,20,30 (m=4) ==")
K = 60
for beta_s, nmax in [("15", 600), ("20", 700), ("30", 1000)]:
    beta = mp.mpf(beta_s)
    F = makeF(beta, 4, nmax)
    phi = lambda th: 4 * (1 - mp.cos(th / 4))
    D0 = F(pi) - F(0)
    maxE = -mp.inf
    argE = mp.mpf(0)
    minr = mp.inf
    argmin = mp.mpf(0)
    for k in range(1, K):
        s = (pi / 2) * mp.mpf(k) / K
        D = F(pi - s) - F(s)
        E = D - 2 * mp.cos(s)
        if E > maxE:
            maxE, argE = E, s
        r = 1 - D / (2 * mp.cos(s))
        if r < minr:
            minr, argmin = r, s
    print("beta=%-3s  D(0)=%-14s maxE=%-13s argmax=%-8s min_rel_slack=%-11s at s=%s" % (
        beta_s, mp.nstr(D0, 10), mp.nstr(maxE, 10), mp.nstr(argE, 6), mp.nstr(minr, 9), mp.nstr(argmin, 6)))
    print("        K(0)/2 =", mp.nstr((2 - D0) / 2, 10))
    guard(beta_s)

print("done %.1fs" % (time.time() - t0))
