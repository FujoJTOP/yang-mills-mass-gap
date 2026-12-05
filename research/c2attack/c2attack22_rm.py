# C2ATTACK-22 (C): R_m(s) = Z_m(s)/Z_m(pi-s) 对 m 的单调性（m=1..8），
# 以及 m=1 精确等号 R_1 = e^{2 beta cos s} 的核对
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


def Zm(theta, beta, m, nmax):
    s = mp.sin(theta)
    tot = mp.mpf(0)
    for n in range(1, nmax + 1):
        tot += n * mp.besseli(n, beta) ** m * mp.sin(n * theta) / s
    return tot


for beta_s, nmax in [("2.3", 120), ("10", 160)]:
    beta = mp.mpf(beta_s)
    print("\n== beta=%s ==" % beta_s)
    for s_s, name in [("0.523598775598299", "pi/6"), ("0.785398163397448", "pi/4"),
                      ("1.2", "1.2"), ("1.3", "1.3")]:
        s = mp.mpf(s_s)
        row = []
        prev = None
        mono = "YES"
        for m in range(1, 9):
            R = Zm(s, beta, m, nmax) / Zm(pi - s, beta, m, nmax)
            row.append(R)
            if prev is not None and R > prev * (1 + mp.mpf('1e-30')):
                mono = "NO"
            prev = R
        print("  s=%-6s R_m (m=1..8): %s" % (name, "  ".join(mp.nstr(x, 10) for x in row)))
        print("          单调降? %s   R_1/e^{2 beta cos s}-1 = %s" % (
            mono, mp.nstr(row[0] / mp.e ** (2 * beta * mp.cos(s)) - 1, 6)))
        guard(beta_s)

print("done %.1fs" % (time.time() - t0))
