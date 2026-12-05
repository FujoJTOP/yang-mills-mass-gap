# C2ATTACK-22 (G): Delta_m(s) = psi_m(pi-s)-psi_m(s) 关于 m 的单调性（m=1..10）
# 若 Delta_m 关于 m 单调降且 Delta_1 = 2cos s，则 (P) 对一切 m 成立。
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


def Delta(beta, m, s, nmax=360):
    F = makeF(beta, m, nmax)
    return F(pi - s) - F(s)


print("== (G1) Delta_m(s) 关于 m（beta=10）==")
beta = mp.mpf("10")
for s_s, nm in [("0.3", "0.3"), ("0.7853981634", "pi/4"), ("1.2", "1.2"), ("1.4", "1.4")]:
    s = mp.mpf(s_s)
    row = []
    prev = None
    mono = "YES"
    for m in range(1, 11):
        d = Delta(beta, m, s)
        row.append(d)
        if prev is not None and d > prev * (1 + mp.mpf('1e-25')):
            mono = "NO"
        prev = d
    print("  s=%-6s Delta_m: %s" % (nm, " ".join(mp.nstr(x, 8) for x in row)))
    print("         单调降? %s   2cos s = %s   Delta_1-2cos s = %s" % (
        mono, mp.nstr(2 * mp.cos(s), 10), mp.nstr(row[0] - 2 * mp.cos(s), 6)))
    guard(nm)

print("\n== (G2) 同样，beta=2.3 与 beta=1 与 beta=0.5 ==")
for beta_s, nmax in [("2.3", 300), ("1", 260), ("0.5", 240)]:
    beta = mp.mpf(beta_s)
    for s_s, nm in [("0.3", "0.3"), ("0.7853981634", "pi/4"), ("1.2", "1.2")]:
        s = mp.mpf(s_s)
        row = []
        prev = None
        mono = "YES"
        for m in range(1, 11):
            d = Delta(beta, m, s, nmax)
            row.append(d)
            if prev is not None and d > prev * (1 + mp.mpf('1e-25')):
                mono = "NO"
            prev = d
        print("  beta=%-4s s=%-6s Delta_m(1..10): %s  单调降? %s" % (
            beta_s, nm, " ".join(mp.nstr(x, 6) for x in row), mono))
        guard(beta_s)

print("\n== (G3) 补：beta=10 的更大 m（12..16）与 m=1 等号核对 ==")
beta = mp.mpf("10")
for m in range(11, 17):
    d = Delta(beta, m, mp.mpf("0.7853981634"), 400)
    print("   m=%d Delta(pi/4)=%s" % (m, mp.nstr(d, 10)))
    guard(str(m))

print("done %.1fs" % (time.time() - t0))
