# c2attack26_variants.py -- C2ATTACK-26: improved small-beta criteria -> beta_1(m).
# (A) 2 S_e <= (1-S)(1-e^{-2 beta})                                [D >= a1(1-S)]
# (B) 2 cos(s) S_e <= Dbar(s) (1-e^{-2 beta cos s}) with
#     Dbar(s) = 1 + 2 rho_2 cos s - S_o - cos(s) S_e4                 [D >= a1 Dbar]
#     S_o = sum_{n odd>=3} n rho_n,  S_e4 = sum_{n even>=4} n rho_n
# (C) same as (B) but with the exact chi_n for n<=NEX and bucketing only n>NEX.
# rho_n = n (I_n/I_1)^m.
import time
import mpmath as mp

mp.mp.dps = 40
t0 = time.time()
print("EST PEAK: 0.0000 GB")
PI = mp.pi


def guard(tag=""):
    if time.time() - t0 > 190:
        print("TIME GUARD(%s)" % tag)
        raise SystemExit(3)


def ive_list(beta, nmax):
    e = mp.e ** (-beta)
    return [mp.besseli(n, beta) * e for n in range(nmax + 1)]


def data(beta, m, nmax):
    ive = ive_list(beta, nmax)
    rho = [mp.mpf(0)] * (nmax + 1)
    for n in range(2, nmax + 1):
        rho[n] = mp.mpf(n) * (ive[n] / ive[1]) ** m
    S = sum(mp.mpf(n) * rho[n] for n in range(2, nmax + 1))
    Se = sum(mp.mpf(n) * rho[n] for n in range(2, nmax + 1) if n % 2 == 0)
    So = sum(mp.mpf(n) * rho[n] for n in range(3, nmax + 1) if n % 2 == 1)
    Se4 = sum(mp.mpf(n) * rho[n] for n in range(4, nmax + 1) if n % 2 == 0)
    return rho, S, Se, So, Se4


def okA(beta, m, nmax):
    rho, S, Se, So, Se4 = data(beta, m, nmax)
    return (S < 1) and (2 * Se <= (1 - S) * (1 - mp.e ** (-2 * beta)))


def okB(beta, m, nmax):
    rho, S, Se, So, Se4 = data(beta, m, nmax)
    NS = 24
    for j in range(NS):
        s = (PI / 2) * mp.mpf(j) / NS
        c = mp.cos(s)
        Dbar = 1 + 2 * rho[2] * c - So - c * Se4
        if Dbar <= 0:
            return False
        if 2 * c * Se > Dbar * (1 - mp.e ** (-2 * beta * c)):
            return False
    return True


def okC(beta, m, nmax, NEX=4):
    rho, S, Se, So, Se4 = data(beta, m, nmax)
    NS = 32
    for j in range(NS):
        s = (PI / 2) * mp.mpf(j) / NS
        c = mp.cos(s)
        if s == 0:
            Dbar = 1 + 2 * rho[2]
            for n in range(3, NEX + 1):
                Dbar += rho[n] * n
            Dbar -= So + Se4
            num = 2 * Se
            if num > Dbar * (1 - mp.e ** (-2 * beta)):
                return False
            continue
        # exact chi for n<=NEX, bucket the rest
        Dbar = 1 + 2 * rho[2] * c
        for n in range(3, NEX + 1):
            chin = mp.sin(n * s) / mp.sin(s)
            Dbar += rho[n] * chin
        Dbar -= So + c * Se4
        if Dbar <= 0:
            return False
        if 2 * c * Se > Dbar * (1 - mp.e ** (-2 * beta * c)):
            return False
    return True


for m in (4, 9, 16):
    out = []
    for name, fn in (("A", okA), ("B", okB), ("C(NEX=4)", lambda b, mm, nm: okC(b, mm, nm, 4)),
                     ("C(NEX=6)", lambda b, mm, nm: okC(b, mm, nm, 6))):
        last = mp.mpf(0)
        b = mp.mpf(0)
        while b <= mp.mpf(12):
            b += mp.mpf("0.05")
            nmax = int(3.2 * float(b)) + 90
            if fn(b, m, nmax):
                last = b
            else:
                break
            guard("m%d%s" % (m, name))
        out.append("%s: beta_1=%-8s" % (name, mp.nstr(last, 5)))
    print("  m=%-2d  %s" % (m, " | ".join(out)))

print("done %.1fs" % (time.time() - t0))
