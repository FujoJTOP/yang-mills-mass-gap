# c2attack24_coarea_test.py -- test R'(a) = E[grad u_1 . grad u]/(m s^2)
# R(a) = E[q_{1,0} | Re(Q)=a] computed from the exact 1D marginal formula.
# E[grad u_1 . grad u] = E[ w - a*PSI ],  PSI = a w + s_a s_w L(beta s_a s_w).
import time
import mpmath as mp

mp.mp.dps = 40
t0 = time.time()
print("EST PEAK: 0.0005 GB")
PI = mp.pi


def guard(tag=""):
    if time.time() - t0 > 200:
        print("TIME GUARD(%s) %.0fs" % (tag, time.time() - t0))
        raise SystemExit(3)


def Lfun(k):
    if k < mp.mpf('1e-25'):
        return k / 3
    return 1 / mp.tanh(k) - 1 / k


def char_rho(beta, nterms):
    I1 = mp.besseli(1, beta)
    return [mp.mpf(0)] + [n * mp.besseli(n, beta) / I1 for n in range(1, nterms + 1)] + [mp.mpf(0)]


def Zser(psi, rho, k):
    # density of product of k iid plaquettes, up to const: sum rho_n^k n^{1-k} chi_n
    if k == 0:
        return mp.mpf(0)
    st = mp.sin(psi); ct = mp.cos(psi)
    s = mp.mpf(0)
    for n in range(1, len(rho) - 1):
        if abs(st) < mp.mpf('1e-30'):
            chi = mp.mpf(n) if ct >= 0 else mp.mpf(((-1) ** (n + 1)) * n)
        else:
            chi = mp.sin(n * psi) / st
        s += rho[n] ** k * mp.mpf(n) ** (1 - k) * chi
    return s


def moments(theta, beta, m, rho, ng=500):
    a = mp.cos(theta); sa = mp.sin(theta)
    numR = mp.mpf(0); den = mp.mpf(0); numG = mp.mpf(0)
    for j in range(1, ng):
        psi = PI * mp.mpf(j) / ng
        w = mp.cos(psi); sw = mp.sin(psi)
        kap = beta * sa * sw
        g = mp.e ** (-beta * (1 - a * w)) * (mp.sinh(kap) / kap if kap > mp.mpf('1e-25') else mp.mpf(1))
        L = Lfun(kap)
        PSI = a * w + sa * sw * L
        phi = sa * w - a * sw * L
        wt = Zser(psi, rho, m - 1) * g * mp.sin(psi) ** 2
        den += wt; numR += wt * PSI; numG += wt * (w - a * PSI)
    return numR / den, numG / den, den


print("m=2: R'(a) finite-difference vs E[w-a*PSI]/(m s_a^2)")
for bs in ["1", "5"]:
    beta = mp.mpf(bs)
    rho = char_rho(beta, 300)
    for ts in ["0.7", "1.6", "2.4"]:
        th = mp.mpf(ts); a = mp.cos(th); sa = mp.sin(th)
        R0, G0, _ = moments(th, beta, 2, rho)
        d = mp.mpf('1e-4')
        Rp, _, _ = moments(th + d, beta, 2, rho)
        Rm, _, _ = moments(th - d, beta, 2, rho)
        dRda = (Rp - Rm) / ((mp.cos(th + d) - mp.cos(th - d)))
        pred = G0 / (2 * sa * sa)
        print("  beta=%s th=%-4s  R=%-12s dR/da=%-14s pred=%-14s rel.diff=%s" % (
            bs, ts, mp.nstr(R0, 10), mp.nstr(dRda, 12), mp.nstr(pred, 12),
            mp.nstr((dRda - pred) / dRda, 5)))
        guard()

print("\nm=4 same test")
for bs in ["1", "5"]:
    beta = mp.mpf(bs)
    rho = char_rho(beta, 300)
    for ts in ["0.7", "1.6", "2.4"]:
        th = mp.mpf(ts); a = mp.cos(th); sa = mp.sin(th)
        R0, G0, _ = moments(th, beta, 4, rho)
        d = mp.mpf('1e-4')
        Rp, _, _ = moments(th + d, beta, 4, rho)
        Rm, _, _ = moments(th - d, beta, 4, rho)
        dRda = (Rp - Rm) / ((mp.cos(th + d) - mp.cos(th - d)))
        pred = G0 / (4 * sa * sa)
        print("  beta=%s th=%-4s  R=%-12s dR/da=%-14s pred=%-14s rel.diff=%s" % (
            bs, ts, mp.nstr(R0, 10), mp.nstr(dRda, 12), mp.nstr(pred, 12),
            mp.nstr((dRda - pred) / dRda, 5)))
        guard()

print("\ndone %.1fs" % (time.time() - t0))
