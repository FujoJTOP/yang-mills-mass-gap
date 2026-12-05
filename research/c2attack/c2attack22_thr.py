# C2ATTACK-22 (D): h 单调性的 beta 阈值（M6, m=4）与 beta=inf 剖面 h_phi 的核对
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


def makeFD(beta, m, nmax):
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
        num = den = dnum = dden = mp.mpf(0)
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
        return m * (1 - num / den), -m * (dnum * den - num * dden) / den ** 2

    return FD


print("\n== (D1) h_phi 的驻点：h_phi' = sin(th/4) - sin(th) = 0 at th=4pi/5 =", mp.nstr(4 * pi / 5, 12))
print("   4pi/5 =", mp.nstr(4 * pi / 5, 12))
for b_s, nmax in [("10", 420), ("20", 700), ("30", 1000)]:
    FD = makeFD(mp.mpf(b_s), 4, nmax)
    th = 4 * pi / 5
    F, dF = FD(th)
    phi = 4 * (1 - mp.cos(th / 4))
    hphi = phi - (1 - mp.cos(th))
    print("   beta=%-3s h(4pi/5)=%-14s h_phi(4pi/5)=%-14s h'(4pi/5)=%-12s (h_phi'=0)" % (
        b_s, mp.nstr(F - (1 - mp.cos(th)), 10), mp.nstr(hphi, 10), mp.nstr(dF - mp.sin(th), 6)))
    guard(b_s)

print("\n== (D2) 阈值：h'(pi-0.05) 与 h'(pi-0.2) 变号的 beta ==")
for b_s in ["3.5", "4", "4.2", "4.4", "4.6", "4.8", "5", "5.5"]:
    beta = mp.mpf(b_s)
    FD = makeFD(beta, 4, 320)
    vals = []
    for eta in [mp.mpf('0.05'), mp.mpf('0.2'), mp.mpf('0.4')]:
        F, dF = FD(pi - eta)
        vals.append(dF - mp.sin(pi - eta))
    print("   beta=%-4s h'(pi-0.05)=%-13s h'(pi-0.2)=%-13s h'(pi-0.4)=%s" % (
        b_s, mp.nstr(vals[0], 8), mp.nstr(vals[1], 8), mp.nstr(vals[2], 8)))
    guard(b_s)

print("\n== (D3) beta=30 vs h_phi 的偏差（说明 beta=inf 结构主导）==")
FD = makeFD(mp.mpf("30"), 4, 1000)
for th_s in ["0.5", "1.5707963267948966", "2.5132741228718345", "3.0"]:
    th = mp.mpf(th_s)
    F, dF = FD(th)
    phi = 4 * (1 - mp.cos(th / 4))
    h = F - (1 - mp.cos(th))
    hphi = phi - (1 - mp.cos(th))
    print("   th=%-10s h=%-14s h_phi=%-14s |h-h_phi|=%-12s" % (
        mp.nstr(th, 6), mp.nstr(h, 10), mp.nstr(hphi, 10), mp.nstr(abs(h - hphi), 6)))
    guard(th_s)

print("done %.1fs" % (time.time() - t0))
