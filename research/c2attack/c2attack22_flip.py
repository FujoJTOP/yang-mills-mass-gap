# C2ATTACK-22 (B): 中心翻转恒等式 E_theta[e^{2 beta S_1}] = e^{2 beta} Z(pi-theta)/Z(theta)
# 的独立数值核对（m=2：一维求积 vs 字符级数）
import time
import mpmath as mp

mp.mp.dps = 60
t0 = time.time()
pi = mp.pi
print("EST PEAK: 0.0000 GB, dps=60")


def guard(tag=""):
    if time.time() - t0 > 205:
        print("TIME GUARD", tag, "%.0fs" % (time.time() - t0))
        raise SystemExit(3)


def quad(f, a, b, deg=8):
    return mp.quad(f, [a, b], method='gauss-legendre', maxdegree=deg)


def NZ(theta, beta):
    """Z_2(theta) 的一维表示：Z = (2/(pi beta sin th)) * NZ"""
    f = lambda t: mp.sin(t) * mp.e ** (-beta * (2 - mp.cos(t) * (1 + mp.cos(theta)))) * mp.sinh(
        beta * mp.sin(t) * mp.sin(theta))
    return quad(f, 0, pi)


def NE(theta, beta):
    """E_theta[e^{2 beta S_1}] = NE/NZ"""
    f = lambda t: mp.sin(t) * mp.e ** (-beta * mp.cos(t) * (1 - mp.cos(theta))) * mp.sinh(
        beta * mp.sin(t) * mp.sin(theta))
    return quad(f, 0, pi)


def Zchar(theta, beta, nmax):
    s = mp.sin(theta)
    tot = mp.mpf(0)
    for n in range(1, nmax + 1):
        tot += n * mp.besseli(n, beta) ** 2 * mp.sin(n * theta) / s
    return tot


print("\n== (B1) Z_2 的求积 vs 字符级数（比值应为 theta-常数）==")
for beta_s, nmax in [("1", 80), ("2.3", 80), ("10", 120)]:
    beta = mp.mpf(beta_s)
    ratios = []
    for th_s in ["0.6", "1.0471975511965976", "1.8", "2.4"]:
        th = mp.mpf(th_s)
        zq = NZ(th, beta) / mp.sin(th)
        zc = Zchar(th, beta, nmax)
        ratios.append(zq / zc)
    print("  beta=%-4s  NZ/(sin*Zchar) = %s" % (beta_s, " | ".join(mp.nstr(x, 16) for x in ratios)))
    guard(beta_s)

print("\n== (B2) 翻转恒等式：NE/NZ  vs  e^{2 beta} NZ(pi-theta)/NZ(theta) ==")
for beta_s in ["0.5", "1", "2.3", "5", "10"]:
    beta = mp.mpf(beta_s)
    for th_s, name in [("1.0471975511965976", "pi/3"), ("1.5707963267948966", "pi/2"),
                       ("2.0943951023931953", "2pi/3"), ("2.6179938779914944", "5pi/6")]:
        th = mp.mpf(th_s)
        lhs = NE(th, beta) / NZ(th, beta)
        rhs = mp.e ** (2 * beta) * NZ(pi - th, beta) / NZ(th, beta)
        print("  beta=%-4s th=%-6s  lhs=%-22s rhs=%-22s  rel.diff=%-10s" % (
            beta_s, name, mp.nstr(lhs, 16), mp.nstr(rhs, 16), mp.nstr(abs(lhs - rhs) / rhs, 4)))
        guard(beta_s)
    # theta = pi/2 处应精确等于 e^{2 beta}
    print("        th=pi/2 检查 E/e^{2beta}-1 =", mp.nstr(NE(pi / 2, beta) / NZ(pi / 2, beta) / mp.e ** (2 * beta) - 1, 6))

print("done %.1fs" % (time.time() - t0))
