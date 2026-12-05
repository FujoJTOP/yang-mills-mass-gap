# C2ATTACK-22 (I): (i) 偶数翻转恒等式 |S|=2（m=2）独立求积核对；(ii) (Q) 的数值 slack
import time
import mpmath as mp

mp.mp.dps = 50
t0 = time.time()
pi = mp.pi
print("EST PEAK: 0.0000 GB, dps=50")


def guard(tag=""):
    if time.time() - t0 > 205:
        print("TIME GUARD", tag, "%.0fs" % (time.time() - t0))
        raise SystemExit(3)


def quad(f, a, b, deg=10):
    return mp.quad(f, [a, b], method='gauss-legendre', maxdegree=deg)


print("== (I1) m=2: int e^{+beta A} / (e^{4 beta} Z_2) 应为 1（偶数恒等式 |S|=2）==")
for beta_s in ["0.5", "2.3", "10"]:
    beta = mp.mpf(beta_s)
    for th_s, nm in [("1.0471975511965976", "pi/3"), ("2.0943951023931953", "2pi/3")]:
        th = mp.mpf(th_s)
        # A = 2 - cos t (1+cos th) - sin t sin th y
        def integrand(sign):
            return lambda t: mp.sin(t) ** 2 * mp.e ** (sign * beta * (
                2 - mp.cos(t) * (1 + mp.cos(th)))) * (
                2 * mp.sinh(sign * beta * mp.sin(t) * mp.sin(th)) / (sign * beta * mp.sin(t) * mp.sin(th)) if abs(mp.sin(t)) > 0 else 2)
        num = quad(integrand(1), 0, pi)
        den = quad(integrand(-1), 0, pi)
        lhs = num / den / mp.e ** (4 * beta)
        print("   beta=%-4s th=%-6s int e^{+bA}/(e^{4b}Z2) - 1 = %s" % (beta_s, nm, mp.nstr(lhs - 1, 6)))
        guard(beta_s)

print("\n== (I2) (Q) 的 slack: (Z(s)/Z(pi-s)) * e^{-2 beta cos s} <= 1 ==")


def Zm(theta, beta, m, nmax):
    s = mp.sin(theta)
    tot = mp.mpf(0)
    for n in range(1, nmax + 1):
        tot += n * mp.besseli(n, beta) ** m * mp.sin(n * theta) / s
    return tot


for beta_s, nmax in [("0.1", 200), ("2.3", 260), ("10", 420), ("30", 1000)]:
    beta = mp.mpf(beta_s)
    out = []
    for s_s, nm in [("0.3", "0.3"), ("0.7853981634", "pi/4"), ("1.2", "1.2"), ("1.4", "1.4")]:
        s = mp.mpf(s_s)
        slack = Zm(s, beta, 4, nmax) / Zm(pi - s, beta, 4, nmax) / mp.e ** (2 * beta * mp.cos(s))
        out.append("%s:%s" % (nm, mp.nstr(slack, 5)))
    print("   beta=%-4s  R*e^{-2bcos s}: %s   (<=1)" % (beta_s, "  ".join(out)))
    guard(beta_s)

print("done %.1fs" % (time.time() - t0))
