# C2ATTACK-43 / step 5 : endpoint values h(+1), h(-1), h'(+1), h'(-1) in terms of L-cumulants
#   L = log P ; lambda_{2k} = L^{(2k)} at the endpoint ; p_k = P^{(2k)}/P there
#   p1 = l2 ; p2 = l4 + 3 l2^2 ; p3 = l6 + 15 l4 l2 + 15 l2^3
#   => l2 = p1 ; l4 = p2 - 3 p1^2 ; l6 = p3 - 15 p2 p1 + 30 p1^3
#   h(+1) = (l2+l4)/3 ; h'(+1) = -(4 l2 + 5 l4 + l6)/15  (same functional form at theta=pi)
import time, sys
print("EST PEAK: scalar mpmath loops, < 80 MB")
import mpmath as mp
mp.mp.dps = 45

def coeffs(m, beta, N=300, tol=mp.mpf('1e-70')):
    c0 = mp.besseli(0, beta)
    a = []
    for n in range(N + 1):
        v = (mp.besseli(n, beta) / c0) ** m
        a.append(v)
        if n > 25 and v < tol:
            break
    a[0] = a[0] / 2
    return a

def cheb_eval(a, u):
    N = len(a) - 1
    F = a[0]; Fp = mp.mpf(0); Fpp = mp.mpf(0); Fppp = mp.mpf(0)
    if N >= 1:
        F += a[1] * u; Fp += a[1]
    Tp, dTp, d2Tp, d3Tp = mp.mpf(1), mp.mpf(0), mp.mpf(0), mp.mpf(0)
    Tc, dTc, d2Tc, d3Tc = u, mp.mpf(1), mp.mpf(0), mp.mpf(0)
    tu = 2 * u
    for n in range(1, N):
        Tn = tu * Tc - Tp; dTn = 2 * Tc + tu * dTc - dTp; d2Tn = 4 * dTc + tu * d2Tc - d2Tp
        d3Tn = 6 * d2Tc + tu * d3Tc - d3Tp
        co = a[n + 1]
        F += co * Tn; Fp += co * dTn; Fpp += co * d2Tn; Fppp += co * d3Tn
        Tp, dTp, d2Tp, d3Tp = Tc, dTc, d2Tc, d3Tc
        Tc, dTc, d2Tc, d3Tc = Tn, dTn, d2Tn, d3Tn
    return F, Fp, Fpp, Fppp

def h_hp(a, u):
    F, Fp, Fpp, Fppp = cheb_eval(a, u)
    r = Fp / F; s = Fpp / F
    return s - r * r, Fppp / F - 3 * (Fpp * Fp) / (F * F) + 2 * r ** 3

def endpoint_data(a, sign):
    N = len(a) - 1
    P = 2 * a[0]; S2 = mp.mpf(0); S4 = mp.mpf(0); S6 = mp.mpf(0)
    for n in range(1, N + 1):
        w = (-1) ** n if sign < 0 else 1
        P += 2 * a[n] * w
        S2 += 2 * a[n] * n**2 * w
        S4 += 2 * a[n] * n**4 * w
        S6 += 2 * a[n] * n**6 * w
    p1 = -S2 / P; p2 = S4 / P; p3 = -S6 / P
    l2 = p1; l4 = p2 - 3 * p1**2; l6 = p3 - 15 * p2 * p1 + 30 * p1**3
    hv = (l2 + l4) / 3
    hpv = -(4 * l2 + 5 * l4 + l6) / 15
    return hv, hpv

for beta in [mp.mpf('0.1'), mp.mpf(1), mp.mpf('2.3'), mp.mpf(10), mp.mpf(50)]:
    for m in [2, 3, 4, 9, 16]:
        a = coeffs(m, beta)
        h1v, hp1v = endpoint_data(a, +1)
        hm1v, hpm1v = endpoint_data(a, -1)
        # numeric checks
        n1 = h_hp(a, 1 - mp.mpf('1e-6'))[0]
        np1 = h_hp(a, 1 - mp.mpf('1e-6'))[1]
        nm1 = h_hp(a, -1 + mp.mpf('1e-6'))[0]
        npm1 = h_hp(a, -1 + mp.mpf('1e-6'))[1]
        print("m=%2d b=%-4s | h(+1)=%s (num %s) | h' (+1)=%+.6e (num %+.6e) | h(-1)=%s | h'(-1)=%+.6e (num %+.6e)"
              % (m, beta, mp.nstr(h1v, 9), mp.nstr(n1, 9), float(hp1v), float(np1),
                 mp.nstr(hm1v, 9), float(hpm1v), float(npm1)))
        sys.stdout.flush()
print("done")
