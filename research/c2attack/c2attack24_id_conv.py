# c2attack24_id_conv.py -- convergence test of the 1D reduction formula in m (ng refinement).
import time
import mpmath as mp

mp.mp.dps = 30
t0 = time.time()
print("EST PEAK: 0.0004 GB")
PI = mp.pi


def char_rho(beta, nterms):
    I1 = mp.besseli(1, beta)
    return [mp.mpf(0)] + [n * mp.besseli(n, beta) / I1 for n in range(1, nterms + 1)] + [mp.mpf(0)]


def Zser(psi, rho, k):
    st = mp.sin(psi); ct = mp.cos(psi)
    s = mp.mpf(0)
    for n in range(1, len(rho) - 1):
        if abs(st) < mp.mpf('1e-25'):
            chi = mp.mpf(n) if ct >= 0 else mp.mpf(((-1) ** (n + 1)) * n)
        else:
            chi = mp.sin(n * psi) / st
        s += rho[n] ** k * mp.mpf(n) ** (1 - k) * chi
    return s


def F_char(theta, rho, m):
    st = mp.sin(theta); num = mp.mpf(0); den = mp.mpf(0)
    for n in range(1, len(rho) - 1):
        chi = mp.sin(n * theta) / st
        num += mp.mpf('0.5') * (rho[n - 1] + rho[n + 1]) * (rho[n] ** (m - 1)) * mp.mpf(n) ** (1 - m) * chi
        den += rho[n] ** m * mp.mpf(n) ** (1 - m) * chi
    return m * (1 - num / den)


def F_1d(theta, beta, m, rho, ng):
    a = mp.cos(theta); sa = mp.sin(theta); k = m - 1
    num = mp.mpf(0); den = mp.mpf(0)
    for j in range(1, ng):
        psi = PI * mp.mpf(j) / ng
        w = mp.cos(psi); sw = mp.sin(psi)
        kap = beta * sa * sw
        g = mp.e ** (-beta * (1 - a * w)) * (mp.sinh(kap) / kap if kap > mp.mpf('1e-25') else mp.mpf(1))
        L = (1 / mp.tanh(kap) - 1 / kap) if kap > mp.mpf('1e-25') else kap / 3
        PSI = a * w + sa * sw * L
        wt = Zser(psi, rho, k) * g * mp.sin(psi) ** 2
        den += wt; num += wt * PSI
    return m * (1 - num / den)


# check m=9 beta=10 theta=2.4 with increasing ng (nterms 60 is plenty at beta=10: terms ~ e^{-0.4 n^2})
beta = mp.mpf(10); m = 9
rho = char_rho(beta, 60)
Fc = F_char(mp.mpf('2.4'), rho, m)
print("F_char(m=9,beta=10,th=2.4) =", mp.nstr(Fc, 16))
for ng in (60, 120, 240, 480, 960):
    t = time.time()
    F1 = F_1d(mp.mpf('2.4'), beta, m, rho, ng)
    print("  ng=%-4d F_1d=%-18s diff=%-12s (%.1fs)" % (ng, mp.nstr(F1, 14), mp.nstr(F1 - Fc, 6), time.time() - t))

# check m=4 beta=10 theta=2.4 for comparison
beta = mp.mpf(10); m = 4
rho = char_rho(beta, 60)
Fc = F_char(mp.mpf('2.4'), rho, m)
print("\nF_char(m=4,beta=10,th=2.4) =", mp.nstr(Fc, 16))
for ng in (60, 120, 240, 480):
    F1 = F_1d(mp.mpf('2.4'), beta, m, rho, ng)
    print("  ng=%-4d F_1d=%-18s diff=%s" % (ng, mp.nstr(F1, 14), mp.nstr(F1 - Fc, 6)))
print("\ndone %.1fs" % (time.time() - t0))
