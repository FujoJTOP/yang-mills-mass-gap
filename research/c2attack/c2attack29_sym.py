# c2attack29_sym.py -- exact 1/beta correction of log E[sin(theta+delta_1) e^{beta R}]
# under the constrained Gaussian on the fibre; compare with the hand formula
#   B(t) = (m-1)(m-5)/(8 m c) + (m-1)(m-2)/(12 m c^3) * sin(t/m)
import sympy as sp

for m in (3, 4, 5):
    beta, s, c, eps = sp.symbols('beta s c eps', positive=True)
    n = m - 1
    es = sp.symbols('e2:%d' % (m + 1))          # e_2..e_m (n of them)
    C = sp.Matrix(n, n, lambda a, b: (1 if a == b else 0) - sp.Rational(1, m))
    ts = sp.symbols('t2:%d' % (m + 1))

    def eta(j):
        if j >= 2:
            return es[j - 2]
        return -sum(es)

    def Emono(poly):
        poly = sp.expand(poly)
        if poly == 0:
            return sp.Integer(0)
        P = sp.Poly(poly, *es)
        res = sp.Integer(0)
        for mono, coef in zip(P.monoms(), P.coeffs()):
            val = sp.exp(sp.Rational(1, 2) * (sp.Matrix(ts).T * C * sp.Matrix(ts))[0])
            for i, p in enumerate(mono):
                for _ in range(p):
                    val = sp.diff(val, ts[i])
            val = val.subs({t: 0 for t in ts})
            res += coef * sp.simplify(val)
        return sp.simplify(res)

    # weight sin(theta+delta_1) up to eps^3 ; exponent beta*R up to needed orders
    d1 = eps * eta(1)
    W = s * (1 - d1**2 / 2) + c * d1 - s * d1**3 / 6
    R = sp.Integer(0)
    for j in range(1, m + 1):
        dj = eps * eta(j)
        # beta*[cos(theta+dj)-c+c/2 dj^2] = sum_k beta*(coef_k) dj^k ,  k>=3
        R += (sp.Rational(0) )
    # build betaR as series in eps using beta = 1/(eps^2 c)
    bet = 1 / (eps**2 * c)
    bR = sp.Integer(0)
    for j in range(1, m + 1):
        dj = eps * eta(j)
        for k in range(3, 8):
            # coefficient of delta^k in cos(theta+delta)-c+delta^2/2
            if k == 3:
                co = s / 6
            elif k == 4:
                co = c / 24
            elif k == 5:
                co = -s / 120
            elif k == 6:
                co = -c / 720
            elif k == 7:
                co = s / 5040
            else:
                co = 0
            if co != 0:
                bR += bet * co * dj**k
    integrand = sp.expand(W * (1 + bR + bR**2 / 2))
    # collect coefficient of eps^2
    integrand = sp.expand(integrand)
    P = sp.Poly(integrand, eps)
    K2 = sp.Integer(0)
    K0 = sp.Integer(0)
    for mono, coef in zip(P.monoms(), P.coeffs()):
        p = mono[0]
        if p == 2:
            K2 += coef
        if p == 0:
            K0 += coef
    K2E = Emono(K2)
    K0E = Emono(K0)
    Bsym = sp.simplify(K2E / (s * c))
    print("m=%d : K0E = %s   (should be s)" % (m, sp.simplify(K0E - s)))
    print("   B_sym(s,c) = %s" % sp.simplify(Bsym))
    Bhand = sp.Rational((m - 1) * (m - 5), 8 * m) / c + sp.Rational((m - 1) * (m - 2), 12 * m) * s / c**3
    print("   B_hand(s,c)= %s" % sp.simplify(Bhand))
    print("   diff       = %s" % sp.simplify(Bsym - Bhand))
    print()
