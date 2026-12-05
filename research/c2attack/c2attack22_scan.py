# C2ATTACK-22 (F): (i) 恒等式 <S_1>_tilt(theta) = 2 - psi(pi-theta)/m 的独立核对（m=2, 求积 vs 级数）；
# (ii) (P) 的 beta 扫描（更密的 beta 网格）；(iii) Delta(s)/(2cos s) 的最大位置
import time
import mpmath as mp

mp.mp.dps = 45
t0 = time.time()
pi = mp.pi
print("EST PEAK: 0.0000 GB, dps=45")


def guard(tag=""):
    if time.time() - t0 > 205:
        print("TIME GUARD", tag, "%.0fs" % (time.time() - t0))
        raise SystemExit(3)


def quad(f, a, b, deg=8):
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
        num = den = mp.mpf(0)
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


print("\n== (F1) m=2: <S_1>_tilt(theta) =? 2 - psi(pi-theta)/2 ==")
for beta_s in ["1", "2.3", "10"]:
    beta = mp.mpf(beta_s)
    F2 = makeF(beta, 2, 200)

    def S1tilt(theta):
        den = quad(lambda t: mp.sin(t) * mp.e ** (-beta * mp.cos(t) * (1 - mp.cos(theta))) * mp.sinh(
            beta * mp.sin(t) * mp.sin(theta)), 0, pi)
        num = quad(lambda t: mp.sin(t) * (1 - mp.cos(t)) * mp.e ** (-beta * mp.cos(t) * (1 - mp.cos(theta)))
                   * mp.sinh(beta * mp.sin(t) * mp.sin(theta)), 0, pi)
        return num / den

    for th_s, nm in [("1.5707963267948966", "pi/2"), ("2.0943951023931953", "2pi/3"),
                     ("2.6179938779914944", "5pi/6")]:
        th = mp.mpf(th_s)
        lhs = S1tilt(th)
        rhs = 2 - F2(pi - th) / 2
        print("   beta=%-4s th=%-6s  <S1>_t=%-20s  2-psi(pi-th)/2=%-20s  diff=%s" % (
            beta_s, nm, mp.nstr(lhs, 15), mp.nstr(rhs, 15), mp.nstr(lhs - rhs, 4)))
        guard(beta_s)

print("\n== (F2) (P) 的 beta 扫描：Delta(0)=psi(pi)-psi(0) 与 min_s K/(2cos s) ==")
SB = [("0.02", 200), ("0.05", 200), ("0.1", 200), ("0.5", 220), ("1", 220), ("2", 240), ("2.3", 240),
      ("3", 260), ("4", 300), ("4.5", 300), ("5", 320), ("6", 360), ("8", 400), ("10", 420),
      ("15", 600), ("20", 700), ("30", 1000), ("40", 1200)]
K = 24
for beta_s, nmax in SB:
    beta = mp.mpf(beta_s)
    F = makeF(beta, 4, nmax)
    D0 = F(pi) - F(0)
    minr = mp.inf
    argmin = mp.mpf(0)
    for k in range(1, K):
        s = (pi / 2) * mp.mpf(k) / K
        D = F(pi - s) - F(s)
        r = 1 - D / (2 * mp.cos(s))
        if r < minr:
            minr, argmin = r, s
    print("   beta=%-4s  Delta(0)=%-13s  K(0)=%-12s  min_rel_slack=%-11s at s=%-7s  (P): %s" % (
        beta_s, mp.nstr(D0, 10), mp.nstr(2 - D0, 10), mp.nstr(minr, 8), mp.nstr(argmin, 6),
        "OK" if minr > 0 else "FAIL"))
    guard(beta_s)

print("done %.1fs" % (time.time() - t0))
