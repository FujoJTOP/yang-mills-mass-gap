# c2attack24_id_conv2.py -- spot checks of the 1D reduction at m=9.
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


for (m, bs, ts, nt) in [(9, "1", "0.7", 60), (9, "5", "2.4", 80), (9, "1", "2.9", 60),
                        (9, "10", "1.6", 60), (9, "10", "2.9", 60), (4, "1", "0.7", 60)]:
    beta = mp.mpf(bs); th = mp.mpf(ts)
    rho = char_rho(beta, nt)
    Fc = F_char(th, rho, m)
    F1 = F_1d(th, beta, m, rho, 240)
    print("m=%-2d beta=%-4s th=%-4s nterms=%-3d  F_char=%-18s F_1d=%-18s diff=%s" % (
        m, bs, ts, nt, mp.nstr(Fc, 14), mp.nstr(F1, 14), mp.nstr(Fc - F1, 4)))
print("done %.1fs" % (time.time() - t0))
