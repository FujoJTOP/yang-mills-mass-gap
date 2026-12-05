# c2attack24_identity.py -- verify the exact coarea identity
#   F_m'(theta) = E[n_0],  n = (q_1^{-1}Q - a q_1)/sin(theta), a=cos(theta),
# equivalently  F_m'(theta) = (1/sin th) E[ Re(q_2...q_m) - cos(th) q_{1,0} ].
# Reduction: F_m' = int Z_{m-1}(psi) g_a(cos psi) phi(cos psi) sin^2 psi dpsi / int Z_{m-1} g_a sin^2
#   phi(w) = s_a w - a s_w L(beta s_a s_w),  L(k)=coth k - 1/k,
#   g_a(w) = e^{-beta(1-a w)} sinh(beta s_a s_w)/(beta s_a s_w),
#   Z_{m-1}(psi) = sum_n rho_n^{m-1} n^{2-m} chi_n(psi), rho_n = n I_n/I_1.
# Also  E[q_{1,0}] = int Z_{m-1} g_a PSI sin^2 / int Z_{m-1} g_a sin^2,  PSI(w)=a w + s_a s_w L(...).
# Compare F' with the character-series derivative and F with the character-series F.
import time
import mpmath as mp

mp.mp.dps = 40
t0 = time.time()
print("EST PEAK: 0.0004 GB")
PI = mp.pi


def guard(tag=""):
    if time.time() - t0 > 200:
        print("TIME GUARD(%s) %.0fs" % (tag, time.time() - t0))
        raise SystemExit(3)


def Lfun(k):
    if k < mp.mpf('1e-25'):
        return k / 3
    return 1 / mp.tanh(k) - 1 / k


def char_data(beta, nterms):
    I1 = mp.besseli(1, beta)
    rho = [mp.mpf(0)] * (nterms + 2)
    for n in range(1, nterms + 2):
        rho[n] = n * mp.besseli(n, beta) / I1
    return rho


def Z_series(psi, rho, mm1):  # density of product of mm1 iid plaquettes (class fn), up to const
    st = mp.sin(psi); ct = mp.cos(psi)
    s = mp.mpf(0)
    for n in range(1, len(rho) - 1):
        chi = mp.mpf(n) if abs(st) < mp.mpf('1e-30') and ct >= 0 else (
            mp.mpf(((-1) ** (n + 1)) * n) if abs(st) < mp.mpf('1e-30') else mp.sin(n * psi) / st)
        s += rho[n] ** mm1 * mp.mpf(n) ** (1 - mm1) * chi
    return s


def F_char(theta, rho, m):
    st = mp.sin(theta)
    num = mp.mpf(0); den = mp.mpf(0)
    for n in range(1, len(rho) - 1):
        chi = mp.mpf(n) if abs(st) < mp.mpf('1e-30') else mp.sin(n * theta) / st
        pm1 = rho[n - 1]
        pp1 = rho[n + 1]
        num += mp.mpf('0.5') * (pm1 + pp1) * (rho[n] ** (m - 1)) * mp.mpf(n) ** (1 - m) * chi
        den += rho[n] ** m * mp.mpf(n) ** (1 - m) * chi
    return m * (1 - num / den)


def Fp_char(theta, rho, m):
    st = mp.sin(theta); ct = mp.cos(theta)
    num = mp.mpf(0); den = mp.mpf(0); dnum = mp.mpf(0); dden = mp.mpf(0)
    for n in range(1, len(rho) - 1):
        if abs(st) < mp.mpf('1e-30'):
            chi = mp.mpf(n) if ct >= 0 else mp.mpf(((-1) ** (n + 1)) * n)
            dchi = mp.mpf(0)
        else:
            chi = mp.sin(n * theta) / st
            dchi = (n * mp.cos(n * theta) * st - mp.sin(n * theta) * ct) / (st * st)
        pm1 = rho[n - 1] if n > 1 else mp.mpf(0)
        pp1 = rho[n + 1]
        A = mp.mpf('0.5') * (pm1 + pp1) * (rho[n] ** (m - 1)) * mp.mpf(n) ** (1 - m)
        B = rho[n] ** m * mp.mpf(n) ** (1 - m)
        num += A * chi; den += B * chi; dnum += A * dchi; dden += B * dchi
    F = m * (1 - num / den)
    dF = -m * (dnum * den - num * dden) / (den * den)
    return F, dF


def F_1d(theta, beta, m, rho, ng=400):
    a = mp.cos(theta); sa = mp.sin(theta)
    mm1 = m - 1
    Znum = mp.mpf(0); Zden = mp.mpf(0); Qnum = mp.mpf(0); Pnum = mp.mpf(0)
    for j in range(1, ng):
        psi = PI * mp.mpf(j) / ng
        w = mp.cos(psi); sw = mp.sin(psi)
        kap = beta * sa * sw
        g = mp.e ** (-beta * (1 - a * w)) * (mp.sinh(kap) / kap if kap > mp.mpf('1e-25') else mp.mpf(1))
        L = Lfun(kap)
        phi = sa * w - a * sw * L
        PSI = a * w + sa * sw * L
        z = Z_series(psi, rho, mm1)
        wt = z * g * mp.sin(psi) ** 2
        Zden += wt
        Qnum += wt * PSI
        Pnum += wt * phi
    return m * (1 - Qnum / Zden), Pnum / Zden


print("compare: character-series (F, F') vs 1D reduced formula (F, F')")
for m in (2, 4, 9):
    print("\n-- m=%d --" % m)
    for bs in ["1", "5", "10"]:
        beta = mp.mpf(bs)
        nterms = int(100 + 14 * float(mp.sqrt(beta)))
        rho = char_data(beta, nterms)
        for ts in ["0.7", "1.6", "2.4", "2.9"]:
            th = mp.mpf(ts)
            Fc, dFc = Fp_char(th, rho, m)
            F1, Fp1 = F_1d(th, beta, m, rho, ng=300)
            print("  beta=%-3s th=%-4s  F: %-14s vs %-14s (d=%-8s)   F': %-14s vs %-14s (d=%-8s)" % (
                bs, ts, mp.nstr(Fc, 12), mp.nstr(F1, 12), mp.nstr(Fc - F1, 3),
                mp.nstr(dFc, 12), mp.nstr(Fp1, 12), mp.nstr(dFc - Fp1, 3)))
            guard("id")
print("\ndone %.1fs" % (time.time() - t0))
