# C2ATTACK-21 NMAX 收敛核对（beta=10, m=4）
import time
import mpmath as mp

mp.mp.dps = 60
t0 = time.time()
pi = mp.pi
print("EST PEAK: 0.0000 GB")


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


beta = mp.mpf('10')
phi = lambda th: 4 * (1 - mp.cos(th / 4))
for th in [mp.mpf('3') * pi / 4, pi - mp.mpf('0.01'), pi - mp.mpf('0.001'), pi]:
    print("theta =", mp.nstr(th, 8))
    for nmax in [280, 420, 560]:
        F = makeF(beta, 4, nmax)
        val = F(th)
        print("   NMAX=%4d  F=%s  delta=%s" % (nmax, mp.nstr(val, 18), mp.nstr(val - phi(th), 18)))
    if time.time() - t0 > 190:
        print("TIME GUARD")
        break
print("done %.1fs" % (time.time() - t0))
