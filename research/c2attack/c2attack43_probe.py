# C2ATTACK-43 / step 4 : cheap structural probes
#  (a) is m -> h_m(u) monotone (would give (*) since h_inf = 0) ?
#  (b) endpoint h'(+1) in terms of moments (sympy series), compare with Richardson extrapolation
import time, sys
t0 = time.time()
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

def h_and_hp(a, u):
    F, Fp, Fpp, Fppp = cheb_eval(a, u)
    r = Fp / F; s = Fpp / F
    return s - r * r, Fppp / F - 3 * (Fpp * Fp) / (F * F) + 2 * r ** 3

print("== m-monotonicity of h_m(u)  (h_inf = 0) ==")
for beta in [mp.mpf(1), mp.mpf('2.3'), mp.mpf(10), mp.mpf(50)]:
    for u in [mp.mpf('-0.9'), mp.mpf('-0.5'), mp.mpf(0), mp.mpf('0.5'), mp.mpf('0.9')]:
        vals = []
        for m in [2, 3, 4, 5, 6, 8, 12, 20, 30]:
            a = coeffs(m, beta)
            vals.append(h_and_hp(a, u)[0])
        mono = all(float(vals[j]) <= float(vals[j + 1]) * (1 + 1e-25) for j in range(len(vals) - 1))
        print("b=%-4s u=%+.1f  h: %s   monotone=%s" % (beta, float(u),
              " ".join(mp.nstr(v, 7) for v in vals), mono))
    sys.stdout.flush()

print("\n== endpoint h'(+1): sympy series in theta, moment formula, and numeric check ==")
import sympy as sp
th = sp.symbols('theta', positive=True)
As, aa, bb, cc, dd = sp.symbols('As aa bb cc dd')
L = As + aa * th**2 / 2 + bb * th**4 / 24 + cc * th**6 / 720 + dd * th**8 / 40320
sx = sp.sin(th); cx = sp.cos(th)
hh = (sx * sp.diff(L, th, 2) - cx * sp.diff(L, th)) / sx**3
ser = sp.series(hh, th, 0, 8).removeO()
t = sp.symbols('t')
ser_t = sp.expand(ser.subs(th**2, t))
h0 = sp.simplify(ser_t.coeff(t, 0))
h1 = sp.simplify(ser_t.coeff(t, 1))
h2 = sp.simplify(ser_t.coeff(t, 2))
print("h(+1)   =", sp.factor(h0))
print("h'(+1)  = -2*h1 =", sp.factor(sp.simplify(-2 * h1)))
print("h''(+1) = 4*h2 + (correction) ; raw 4*h2 =", sp.factor(sp.simplify(4 * h2)))

f_h0 = sp.lambdify((As, aa, bb, cc, dd), h0, 'mpmath')
f_h1 = sp.lambdify((As, aa, bb, cc, dd), sp.simplify(-2 * h1), 'mpmath')

def moments(a, sign=1):
    N = len(a) - 1
    S = [mp.mpf(0)] * 5
    for n in range(1, N + 1):
        w = (-1) ** n if sign < 0 else 1
        for j, k in enumerate([0, 2, 4, 6, 8]):
            S[j] += 2 * a[n] * (n ** k) * w
    return S

for sign, tag in [(1, '+1'), (-1, '-1')]:
    for beta in [mp.mpf(1), mp.mpf('2.3'), mp.mpf(10)]:
        for m in [2, 3, 4, 9]:
            a = coeffs(m, beta)
            S0, S2, S4, S6, S8 = moments(a, sign)
            P = 1 + S0
            aa_v, bb_v, cc_v, dd_v = -S2 / P, S4 / P, -S6 / P, S8 / P
            v0 = f_h0(0, aa_v, bb_v, cc_v, dd_v)
            v1 = f_h1(0, aa_v, bb_v, cc_v, dd_v)
            # numeric Richardson: h'(u) at u = +-1  via u = sign*(1-eps)
            uu = sign * (1 - mp.mpf('1e-3'))
            hn = h_and_hp(a, uu)[1]
            print("u=%-3s m=%d b=%-4s : h endpoint(formula)=%s  h'(formula)=%s   h'(numeric at |u|=1-1e-3)=%s"
                  % (tag, m, beta, mp.nstr(v0, 10), mp.nstr(v1, 10), mp.nstr(hn, 10)))
        sys.stdout.flush()
print("\nDONE %.1fs" % (time.time() - t0))
