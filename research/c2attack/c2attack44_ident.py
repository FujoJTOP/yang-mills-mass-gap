# C2ATTACK-44 identity audit: check the [T] claims of the calibration doc.
#  I1: Z_beta(theta) = sum_{n>=1} n I_n^m sin(n theta)/sin(theta)  ==  -I_0^m P_m'(theta)/(2 sin theta)
#  I2: Z(pi-s)/Z(s) == P_m'(pi-s)/P_m'(s)                       (R_m is a DERIVATIVE ratio)
#  I3: Delta = -d/dbeta log R_m  ==  psi(pi-s) - psi(s)  with C2ATTACK-25's closed psi
#  I4: m=1: Z_beta(theta) proportional to exp(beta cos theta)   (Delta_1 = 2 cos s exactly)
#  I5: SU(2) transplant lemma:  Z(pi-s) - e^{-2 beta cos s} Z(s) >= 0   (min over grid)
import time
t0 = time.time()
def guard(tag=""):
    if time.time() - t0 > 200:
        print("TIME GUARD: aborting at %.0fs  %s" % (time.time() - t0, tag))
        raise SystemExit(3)

print("EST PEAK: 0.0002 GB (scalars only)")
import mpmath as mp
mp.mp.dps = 50

def Z(beta, m, th, N):
    s = mp.fsum([n * mp.besseli(n, beta)**m * mp.sin(n * th) for n in range(1, N + 1)])
    return s / mp.sin(th)

def Zpref(beta, m, th, N):
    # full block weight Z_beta(theta) = e^{-beta m}(2/beta)^m * Z(beta,m,th,N)
    return mp.e**(-beta * m) * (2 / beta)**m * Z(beta, m, th, N)

def Pm(beta, m, th, N):
    cs = [mp.besseli(n, beta) / mp.besseli(0, beta) for n in range(0, N + 1)]
    return 1 + 2 * mp.fsum([cs[n]**m * mp.cos(n * th) for n in range(1, N + 1)])

def dPm(beta, m, th, N):
    cs = [mp.besseli(n, beta) / mp.besseli(0, beta) for n in range(0, N + 1)]
    return -2 * mp.fsum([n * cs[n]**m * mp.sin(n * th) for n in range(1, N + 1)])

def psi_closed(beta, m, th, N):
    num = mp.fsum([n * mp.besseli(n, beta)**(m - 1) *
                   (mp.besseli(n - 1, beta) + mp.besseli(n + 1, beta)) / 2 *
                   mp.sin(n * th) for n in range(1, N + 1)])
    den = mp.fsum([n * mp.besseli(n, beta)**m * mp.sin(n * th) for n in range(1, N + 1)])
    return m * (1 + 1 / beta) - m * num / den

print("=" * 76)
print("[I1] Z(beta,theta) vs  -I_0^m P_m'(theta)/(2 sin theta)   (relative difference)")
worst1 = mp.mpf(0)
for m in [1, 2, 3, 4, 9]:
    for b in [mp.mpf(1), mp.mpf('2.3'), mp.mpf(10)]:
        N = 80 if b <= 3 else 220
        for th in [mp.mpf('0.3'), mp.mpf(1), mp.mpf(2), mp.mpf('2.9')]:
            A = Z(b, m, th, N)
            B = -mp.besseli(0, b)**m * dPm(b, m, th, N) / (2 * mp.sin(th))
            r = abs(A - B) / abs(A)
            worst1 = max(worst1, r)
            guard("I1")
print("   worst relative difference over 60 points = %s" % mp.nstr(worst1, 6))

print("=" * 76)
print("[I2] R_m = Z(pi-s)/Z(s)  vs  P_m'(pi-s)/P_m'(s)")
worst2 = mp.mpf(0)
for m in [1, 2, 4, 9]:
    for b in [mp.mpf(1), mp.mpf('2.3'), mp.mpf(10)]:
        N = 80 if b <= 3 else 220
        for s in [mp.mpf('0.1'), mp.mpf('0.5'), mp.mpf(1), mp.mpf('1.4')]:
            A = Z(b, m, mp.pi - s, N) / Z(b, m, s, N)
            B = dPm(b, m, mp.pi - s, N) / dPm(b, m, s, N)
            r = abs(A - B) / abs(A)
            worst2 = max(worst2, r)
            guard("I2")
print("   worst relative difference over 48 points = %s" % mp.nstr(worst2, 6))

print("=" * 76)
print("[I3] Delta = -d/dbeta log R_m   vs   psi(pi-s)-psi(s) [C2ATTACK-25 closed form]")
worst3 = mp.mpf(0)
for m in [2, 4, 9]:
    for b in [mp.mpf(1), mp.mpf('2.3')]:
        N = 80 if b <= 3 else 220
        for s in [mp.mpf('0.5'), mp.mpf(1)]:
            A = -mp.diff(lambda bb: mp.log(Z(bb, m, mp.pi - s, N) / Z(bb, m, s, N)), b)
            B = psi_closed(b, m, mp.pi - s, N) - psi_closed(b, m, s, N)
            r = abs(A - B) / abs(A)
            worst3 = max(worst3, r)
            print("   m=%d beta=%-4s s=%-4s  Delta=%-22.15g  closed=%-22.15g  reldiff=%s"
                  % (m, b, s, float(A), float(B), mp.nstr(r, 4)))
            guard("I3")
print("   worst relative difference = %s" % mp.nstr(worst3, 6))

print("=" * 76)
print("[I4] m=1: Z_beta(theta) / exp(beta cos theta) must be theta-independent")
import math
for b in [mp.mpf('0.7'), mp.mpf(3)]:
    vals = [Zpref(b, 1, th, 120) / mp.e**(b * mp.cos(th)) for th in
            [mp.mpf('0.2'), mp.mpf('1.0'), mp.mpf('2.0'), mp.mpf('3.0')]]
    spread = (max(vals) - min(vals)) / abs(vals[0])
    print("   beta=%-4s  ratio at theta=0.2/1.0/2.0/3.0 spread = %s" % (b, mp.nstr(spread, 4)))

print("=" * 76)
print("[I5] SU(2) transplant lemma:  G := Z(pi-s) - e^{-2 beta cos s} Z(s)  >= 0 ?  (G/Z(pi-s))")

def Zlim(beta, m, th0, N):
    """theta -> 0 or pi limit of Z (sin th cancellation)"""
    if th0 == 0:
        return mp.fsum([n * n * mp.besseli(n, beta)**m for n in range(1, N + 1)])
    return -mp.fsum([n * n * mp.besseli(n, beta)**m * (-1)**n for n in range(1, N + 1)])

gmin = None; gpt = None
for m in [1, 2, 3, 4, 9, 16]:
    for b in [mp.mpf('0.05'), mp.mpf('0.1'), mp.mpf('0.5'), mp.mpf(1), mp.mpf('2.3'), mp.mpf(5), mp.mpf(10), mp.mpf(20)]:
        N = 60 if b <= 1 else (120 if b <= 5 else 240)
        for k in range(1, 13):
            s = mp.pi / 2 * mp.mpf(k) / 12
            G = Z(b, m, mp.pi - s, N) - mp.e**(-2 * b * mp.cos(s)) * Z(b, m, s, N)
            rel = G / Z(b, m, mp.pi - s, N)
            if gmin is None or rel < gmin:
                gmin = rel; gpt = (m, b, mp.nstr(s, 4))
            guard("I5")
        # s = 0 endpoint with limit formulas
        G0 = Zlim(b, m, mp.pi, N) - mp.e**(-2 * b) * Zlim(b, m, 0, N)
        rel0 = G0 / Zlim(b, m, mp.pi, N) if G0 < 0 else G0 / Zlim(b, m, mp.pi, N)
        if gmin is None or rel0 < gmin:
            gmin = rel0; gpt = (m, b, '0')
print("   min over grid of  G/Z(pi-s) = %s   at (m,beta,s)=%s" % (mp.nstr(gmin, 8), gpt))

print("=" * 76)
print("[I6] same but for the CIRCLE density ratio D_m = P_m(pi-s)/P_m(s) vs c (C2ATTACK-28 2.2)")
dmin = None; dpt = None
for m in [2, 4, 9]:
    for b in [mp.mpf('0.1'), mp.mpf(1), mp.mpf('2.3'), mp.mpf(10)]:
        N = 80 if b <= 3 else 220
        for k in range(1, 12):
            s = mp.pi / 2 * mp.mpf(k) / 12
            D = Pm(b, m, mp.pi - s, N) / Pm(b, m, s, N) * mp.e**(2 * b * mp.cos(s))
            if dmin is None or D < dmin:
                dmin = D; dpt = (m, b, s)
            guard("I6")
print("   min over grid of  D_m/c = %s   at (m,beta,s)=%s" % (mp.nstr(dmin, 8), dpt))
print("DONE in %.1f s" % (time.time() - t0))
