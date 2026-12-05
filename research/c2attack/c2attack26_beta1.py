# c2attack26_beta1.py -- C2ATTACK-26: final small-beta windows beta_1(m).
# Criterion (C'): for all s in [0,pi/2]      (D(s) = sum_n a_n chi_n(s), a_n = n I_n^m)
#     2 cos(s) S_e  <=  Dbar(s) (1 - e^{-2 beta cos s}),      S_e = sum_{n even} n rho_n,
#     Dbar(s) = 1 + 2 rho_2 cos s + sum_{3<=n<=NEX} rho_n chi_n(s)
#               - sum_{odd n>NEX} n rho_n - cos(s) sum_{even n>NEX} n rho_n   <=  D(s)/a_1 .
# Ceiling (D): same but with the exact Dbar = D/a_1 (a numerical check; the method's best case).
import time
import mpmath as mp

mp.mp.dps = 45
t0 = time.time()
print("EST PEAK: 0.0000 GB")
PI = mp.pi


def guard(tag=""):
    if time.time() - t0 > 185:
        print("TIME GUARD(%s)" % tag)
        raise SystemExit(3)


def ive_list(beta, nmax):
    e = mp.e ** (-beta)
    return [mp.besseli(n, beta) * e for n in range(nmax + 1)]


def built(beta, m, nmax):
    ive = ive_list(beta, nmax)
    rho = [mp.mpf(0)] * (nmax + 1)
    for n in range(2, nmax + 1):
        rho[n] = mp.mpf(n) * (ive[n] / ive[1]) ** m
    return rho


def okC(beta, m, nmax, NEX=6, NS=24):
    rho = built(beta, m, nmax)
    Se = sum(mp.mpf(n) * rho[n] for n in range(2, nmax + 1) if n % 2 == 0)
    So_hi = sum(mp.mpf(n) * rho[n] for n in range(NEX + 1, nmax + 1) if n % 2 == 1)
    Se_hi = sum(mp.mpf(n) * rho[n] for n in range(NEX + 1, nmax + 1) if n % 2 == 0)
    for j in range(NS):
        s = (PI / 2) * mp.mpf(j) / NS
        c = mp.cos(s)
        Dbar = 1 + 2 * rho[2] * c
        for n in range(3, NEX + 1):
            if n % 2 == 0:
                Dbar += rho[n] * (mp.sin(n * s) / mp.sin(s) if s != 0 else mp.mpf(n))
            else:
                Dbar += rho[n] * (mp.sin(n * s) / mp.sin(s) if s != 0 else mp.mpf(n))
        Dbar -= So_hi + c * Se_hi
        if Dbar <= 0:
            return False
        if 2 * c * Se > Dbar * (1 - mp.e ** (-2 * beta * c)):
            return False
    return True


def okD(beta, m, nmax, NS=32):
    """ceiling: exact D(s) (numerical), numerator bound only."""
    rho = built(beta, m, nmax)
    Se = sum(mp.mpf(n) * rho[n] for n in range(2, nmax + 1) if n % 2 == 0)
    for j in range(NS):
        s = (PI / 2) * mp.mpf(j) / NS
        c = mp.cos(s)
        D = mp.mpf(1)
        for n in range(2, nmax + 1):
            D += rho[n] * (mp.sin(n * s) / mp.sin(s) if s != 0 else mp.mpf(n))
        if D <= 0:
            return False
        if 2 * c * Se > D * (1 - mp.e ** (-2 * beta * c)):
            return False
    return True


for m in (4, 9, 16):
    row = []
    for name, fn in (("C'(NEX=6)", lambda b, mm, nm: okC(b, mm, nm, 6)),
                     ("C'(NEX=10)", lambda b, mm, nm: okC(b, mm, nm, 10)),
                     ("D(ceiling)", okD)):
        last = mp.mpf(0)
        b = mp.mpf(0)
        while b < mp.mpf(25):
            b += mp.mpf("0.05")
            nmax = int(3.3 * float(b)) + 90
            if fn(b, m, nmax):
                last = b
            else:
                break
            guard("m%d%s" % (m, name))
        row.append("%s beta_1=%-7s" % (name, mp.nstr(last, 5)))
    print("  m=%-2d  %s" % (m, " | ".join(row)))

print("done %.1fs" % (time.time() - t0))
