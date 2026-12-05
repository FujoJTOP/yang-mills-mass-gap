# C2ATTACK-22 (E): 方差比较 Var_theta(S_W) = d^2/dbeta^2 log Z(theta)
# 检验 Var_s <= Var_{pi-s}（s in [0,pi/2]）——F(beta)=log[Z(s)/Z(pi-s)]-2 beta cos s 的凹性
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


def makeG(beta, m, nmax):
    """返回 (psi, Var) 由 G=sum r_n^m n^{1-m} chi_n 的 G,G',G'' 精确算出。"""
    I = [mp.besseli(n, beta) for n in range(0, nmax + 3)]
    I1 = I[1]
    Ip = [mp.mpf(0)] * (nmax + 3)
    Ipp = [mp.mpf(0)] * (nmax + 3)
    for n in range(1, nmax + 1):
        Ip[n] = (I[n - 1] + I[n + 1]) / 2
        Ipp[n] = (I[n - 2] if n >= 2 else I[1]) / 4 + I[n] / 2 + I[n + 2] / 4
    I1p = Ip[1]
    I1pp = Ipp[1]
    r = [mp.mpf(0)] * (nmax + 1)
    rp = [mp.mpf(0)] * (nmax + 1)
    rpp = [mp.mpf(0)] * (nmax + 1)
    for n in range(1, nmax + 1):
        r[n] = n * I[n] / I1
        rp[n] = n * (Ip[n] * I1 - I[n] * I1p) / I1 ** 2
        rpp[n] = n * (Ipp[n] * I1 - I[n] * I1pp) / I1 ** 2 - 2 * n * (Ip[n] * I1 - I[n] * I1p) * I1p / I1 ** 3
    C = [mp.mpf(0)] * (nmax + 1)
    C1 = [mp.mpf(0)] * (nmax + 1)
    C2 = [mp.mpf(0)] * (nmax + 1)
    for n in range(1, nmax + 1):
        nm = mp.mpf(n) ** (1 - m)
        C[n] = r[n] ** m * nm
        C1[n] = m * r[n] ** (m - 1) * rp[n] * nm
        C2[n] = (m * (m - 1) * r[n] ** (m - 2) * rp[n] ** 2 + m * r[n] ** (m - 1) * rpp[n]) * nm

    def GV(theta):
        st = mp.sin(theta)
        ct = mp.cos(theta)
        g = g1 = g2 = mp.mpf(0)
        if abs(st) < mp.mpf('1e-45'):
            for n in range(1, nmax + 1):
                chi = mp.mpf(n) if ct >= 0 else mp.mpf(((-1) ** (n + 1)) * n)
                g += C[n] * chi
                g1 += C1[n] * chi
                g2 += C2[n] * chi
        else:
            for n in range(1, nmax + 1):
                chi = mp.sin(n * theta) / st
                g += C[n] * chi
                g1 += C1[n] * chi
                g2 += C2[n] * chi
        psi = -g1 / g
        var = g2 / g - (g1 / g) ** 2
        return psi, var

    return GV


print("\n== (E1) psi 与 C2ATTACK-18/21 的 F 口径一致性（m=4, beta=10, th=pi/4）==")
GV = makeG(mp.mpf("10"), 4, 420)
psi, var = GV(pi / 4)
print("   psi(pi/4)=%s  Var(pi/4)=%s" % (mp.nstr(psi, 18), mp.nstr(var, 18)))

print("\n== (E2) Var(pi-th) - Var(th) 的符号（m=4）==")
for beta_s, nmax in [("0.5", 220), ("1", 220), ("2.3", 260), ("5", 320), ("10", 420), ("20", 700), ("30", 1000)]:
    beta = mp.mpf(beta_s)
    GV = makeG(beta, 4, nmax)
    out = []
    ok = True
    for s_s in ["0.3", "0.7853981634", "1.2", "1.4"]:
        s = mp.mpf(s_s)
        _, v1 = GV(s)
        _, v2 = GV(pi - s)
        d = v2 - v1
        out.append(mp.nstr(d, 8))
        if d < 0:
            ok = False
    print("   beta=%-4s  Var(pi-s)-Var(s) @ s=0.3,pi/4,1.2,1.4 : %s   => %s" % (
        beta_s, " / ".join(out), "Var 强扭侧更大 OK" if ok else "**符号反了**"))
    guard(beta_s)

print("\n== (E3) 同上，m=2 与 m=9（beta=10）==")
for m, nmax in [(2, 200), (9, 500)]:
    GV = makeG(mp.mpf("10"), m, nmax)
    out = []
    for s_s in ["0.3", "0.7853981634", "1.2", "1.4"]:
        s = mp.mpf(s_s)
        _, v1 = GV(s)
        _, v2 = GV(pi - s)
        out.append(mp.nstr(v2 - v1, 8))
    print("   m=%d  Var(pi-s)-Var(s): %s" % (m, " / ".join(out)))
    guard(str(m))

print("\n== (E4) F(beta)=log[Z(s)/Z(pi-s)]-2 beta cos s 的凹性：二阶差商 ==")
# 用 psi 的 beta 导数：F'' = Var_s - Var_{pi-s}; 同时用 F 的数值二阶差分交叉核对
for beta_s, nmax in [("2.3", 260), ("5", 320), ("10", 420)]:
    beta = mp.mpf(beta_s)
    h = mp.mpf("0.05")
    Gp = makeG(beta + h, 4, nmax)
    Gm = makeG(beta - h, 4, nmax)
    G0 = makeG(beta, 4, nmax)
    s = mp.mpf("0.8")
    # F = log Z(s) - log Z(pi-s) - 2 beta cos s ; 用 psi 积分关系: F' = psi(pi-s)-psi(s)-2cos s
    Fp = Gp(pi - s)[0] - Gp(s)[0] - 2 * mp.cos(s)
    Fm = Gm(pi - s)[0] - Gm(s)[0] - 2 * mp.cos(s)
    F0 = G0(pi - s)[0] - G0(s)[0] - 2 * mp.cos(s)
    print("   beta=%-4s  F'(beta-h)=%-14s F'(beta)=%-14s F'(beta+h)=%-14s  dF'/dbeta=%s" % (
        beta_s, mp.nstr(Fm, 9), mp.nstr(F0, 9), mp.nstr(Fp, 9), mp.nstr((Fp - Fm) / (2 * h), 8)))
    guard(beta_s)

print("done %.1fs" % (time.time() - t0))
