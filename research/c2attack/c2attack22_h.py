# C2ATTACK-22 (A): M6 (m=4) 的 h(theta)=psi-(1-cos) 剖面、h'、单调性、(P) 余量
# 7 个 beta: 0.1 / 1 / 2.3 / 10 / 15 / 20 / 30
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


def makeFD(beta, m, nmax):
    """返回 (psi, psi') = (F, F')，F 承 C2ATTACK-18/21 的字符级数口径。"""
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

    def FD(theta):
        st = mp.sin(theta)
        ct = mp.cos(theta)
        num = mp.mpf(0)
        den = mp.mpf(0)
        dnum = mp.mpf(0)
        dden = mp.mpf(0)
        if abs(st) < mp.mpf('1e-45'):
            for n in range(1, nmax + 1):
                chi = mp.mpf(n) if ct >= 0 else mp.mpf(((-1) ** (n + 1)) * n)
                num += A[n] * chi
                den += B[n] * chi
        else:
            st2 = st * st
            for n in range(1, nmax + 1):
                sn = mp.sin(n * theta)
                cs = mp.cos(n * theta)
                chi = sn / st
                dchi = (mp.mpf(n) * cs * st - sn * ct) / st2
                num += A[n] * chi
                den += B[n] * chi
                dnum += A[n] * dchi
                dden += B[n] * dchi
        F = m * (1 - num / den)
        dF = -m * (dnum * den - num * dden) / den ** 2
        return F, dF

    return FD


CASES = [("0.1", 200), ("1", 220), ("2.3", 240), ("10", 420), ("15", 600), ("20", 700), ("30", 1000)]
NG = 40  # theta = k*pi/NG, k=0..NG

print("\n== (A1) h 剖面 7 个 beta（theta = k*pi/40）==")
for beta_s, nmax in CASES:
    beta = mp.mpf(beta_s)
    FD = makeFD(beta, 4, nmax)
    rows = []
    for k in range(NG + 1):
        th = pi * mp.mpf(k) / NG
        F, dF = FD(th)
        h = F - (1 - mp.cos(th))
        hp = dF - mp.sin(th)
        rows.append((th, F, dF, h, hp))
    for k in [0, 5, 10, 15, 20, 25, 30, 35, 40]:
        th, F, dF, h, hp = rows[k]
        print("  beta=%-4s th=%-9s psi=%-15s h=%-16s h'=%-14s" % (
            beta_s, mp.nstr(th, 6), mp.nstr(F, 10), mp.nstr(h, 10), mp.nstr(hp, 8)))
    # 单调性：h' <= 0 是否在全部内点成立
    npos = 0
    argpos = []
    for k in range(1, NG):
        th, F, dF, h, hp = rows[k]
        if hp > 0:
            npos += 1
            argpos.append(mp.nstr(th, 5))
    hmin = min(rows[k][3] for k in range(NG + 1))
    argmin = [rows[k][0] for k in range(NG + 1) if rows[k][3] == hmin][0]
    print("  beta=%-4s 内点 h'>0 个数=%d/39  位置=%s  min h=%-12s at th=%s" % (
        beta_s, npos, argpos[:8], mp.nstr(hmin, 10), mp.nstr(argmin, 6)))
    guard(beta_s)

print("\n== (A2) (P) 余量：K(s)=2cos s-Delta(s)，80 点 s 网格 ==")
S = 80
for beta_s, nmax in CASES:
    beta = mp.mpf(beta_s)
    FD = makeFD(beta, 4, nmax)
    minr = mp.inf
    argmin = mp.mpf(0)
    maxDelta = -mp.inf
    argmax = mp.mpf(0)
    for k in range(S + 1):
        s = (pi / 2) * mp.mpf(k) / S
        D = FD(pi - s)[0] - FD(s)[0]
        r = (2 * mp.cos(s) - D) / (2 * mp.cos(s)) if k < S else mp.mpf(1)
        if k < S and r < minr:
            minr, argmin = r, s
        if D > maxDelta:
            maxDelta, argmax = D, s
    D0 = FD(pi)[0] - FD(0)[0]
    print("  beta=%-4s D(0)=%-13s K(0)=%-12s min_rel_slack=%-11s at s=%-8s  max Delta=%-12s at s=%s" % (
        beta_s, mp.nstr(D0, 10), mp.nstr(2 - D0, 10), mp.nstr(minr, 9), mp.nstr(argmin, 6),
        mp.nstr(maxDelta, 10), mp.nstr(argmax, 6)))
    guard(beta_s)

print("\n== (A3) 接近 pi 的 h'：beta 扫描（theta = pi-eta）==")
for beta_s, nmax in [("0.1", 200), ("1", 220), ("2.3", 240), ("4", 300), ("5", 350), ("6", 400),
                     ("8", 420), ("10", 420), ("15", 600), ("20", 700)]:
    beta = mp.mpf(beta_s)
    FD = makeFD(beta, 4, nmax)
    out = []
    for eta in [mp.mpf('0.05'), mp.mpf('0.2'), mp.mpf('0.4'), mp.mpf('0.6')]:
        F, dF = FD(pi - eta)
        out.append(mp.nstr(dF - mp.sin(pi - eta), 6))
    print("  beta=%-4s  h'(pi-eta), eta=0.05/0.2/0.4/0.6:  %s" % (beta_s, " / ".join(out)))
    guard(beta_s)

print("done %.1fs" % (time.time() - t0))
