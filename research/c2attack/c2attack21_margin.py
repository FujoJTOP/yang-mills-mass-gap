# C2ATTACK-21 补充：相对余量、积分余量、K 的关键值
import time
import mpmath as mp

mp.mp.dps = 60
t0 = time.time()
pi = mp.pi
print("EST PEAK: 0.0000 GB")


def guard(tag=""):
    if time.time() - t0 > 200:
        print("TIME GUARD", tag, time.time() - t0)
        raise SystemExit(3)


def quad(f, a, b, deg=7):
    return mp.quad(f, [a, b], method='gauss-legendre', maxdegree=deg)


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
        if abs(st) < mp.mpf('1e-45'):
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


K = 240
for beta_s, m, nmax in [("0.1", 4, 200), ("1", 4, 220), ("2.3", 4, 240), ("10", 4, 420), ("10", 9, 420)]:
    beta = mp.mpf(beta_s)
    F = makeF(beta, m, nmax)
    phi = lambda th: m * (1 - mp.cos(th / m))
    # integral margin
    Iw = quad(lambda s: (F(pi - s) - F(s)) * mp.sin(s) ** 2 * mp.cos(s), 0, pi / 2)
    ppi = (8 / pi) * Iw
    marg = pi / 8 - Iw
    # relative slack min
    minr = mp.inf
    argr = mp.mpf(0)
    for k in range(1, K):
        s = (pi / 2) * mp.mpf(k) / K
        D = F(pi - s) - F(s)
        Kb = 2 * mp.cos(s) - D
        r = Kb / (2 * mp.cos(s))
        if r < minr:
            minr, argr = r, s
    # key values
    def Kval(s):
        return 2 * mp.cos(s) - (F(pi - s) - F(s))
    print("beta=%-4s m=%d  pi_pair=%-13s margin=%-13s 1-pi=%-12s min_rel_slack=%-10s at s=%-8s  K(0)=%-11s K(pi/4)=%-11s K(3pi/8)=%-11s" % (
        beta_s, m, mp.nstr(ppi, 10), mp.nstr(marg, 10), mp.nstr(1 - ppi, 10), mp.nstr(minr, 8),
        mp.nstr(argr, 6), mp.nstr(Kval(0), 9), mp.nstr(Kval(pi / 4), 9), mp.nstr(Kval(3 * pi / 8), 9)))
    guard(beta_s)

print("done %.1fs" % (time.time() - t0))
