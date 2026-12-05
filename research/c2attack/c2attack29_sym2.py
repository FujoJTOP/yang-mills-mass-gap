# c2attack29_sym2.py -- exact 1/beta correction of log E[sin(theta+delta_1) e^{beta R}]
# fast version: MGF Taylor + monomial coefficient extraction
import sympy as sp
from sympy import factorial

for m in (3, 4, 5):
    s, c, eps = sp.symbols('s c eps', positive=True)
    n = m - 1
    es = sp.symbols('e2:%d' % (m + 1))
    ts = sp.symbols('t2:%d' % (m + 1))
    C = sp.Matrix(n, n, lambda a, b: (1 if a == b else 0) - sp.Rational(1, m))
    quad = (sp.Matrix(ts).T * C * sp.Matrix(ts))[0] / 2
    z = sp.symbols('z')
    mgf = sp.expand(sp.series(sp.exp(z), z, 0, 7).removeO().subs(z, quad))
    Pm = sp.Poly(mgf, *ts)

    def Emono(mono):
        """expectation of prod es[i]**mono[i] under covariance C"""
        mon = sp.Integer(1)
        fac = sp.Integer(1)
        for i, p in enumerate(mono):
            mon *= ts[i] ** p
            fac *= factorial(p)
        return sp.simplify(Pm.coeff_monomial(mon) * fac)

    def eta(j):
        if j >= 2:
            return es[j - 2]
        return -sum(es)

    d1 = eps * eta(1)
    W = s * (1 - d1**2 / 2) + c * d1 - s * d1**3 / 6 + c * d1**4 / 24
    bet = 1 / (eps**2 * c)
    bR = sp.Integer(0)
    coefs = {3: s / 6, 4: c / 24, 5: -s / 120, 6: -c / 720}
    for j in range(1, m + 1):
        dj = eps * eta(j)
        for k, co in coefs.items():
            bR += bet * co * dj**k
    integrand = sp.expand(W * (1 + bR + bR**2 / 2))
    P = sp.Poly(integrand, eps)
    K2 = sp.Integer(0)
    K0 = sp.Integer(0)
    for mono, co in zip(P.monoms(), P.coeffs()):
        if mono[0] == 0:
            K0 += co
        if mono[0] == 2:
            K2 += co
    K0E = Emono(sp.Poly(K0, *es).monoms()[0]) if False else None
    # evaluate expectations monomial by monomial
    def Eof(expr):
        expr = sp.expand(expr)
        P2 = sp.Poly(expr, *es)
        tot = sp.Integer(0)
        for mon_, co_ in zip(P2.monoms(), P2.coeffs()):
            tot += co_ * Emono(mon_)
        return sp.simplify(tot)

    print("m=%d : E[leading] - s = %s" % (m, sp.simplify(Eof(K0) - s)))
    Bsym = sp.simplify(Eof(K2) / (s * c))
    Bhand = sp.Rational((m - 1) * (m - 5), 8 * m) / c + sp.Rational((m - 1) * (m - 2), 12 * m) * s / c**3
    print("   B_sym  = %s" % Bsym)
    print("   B_hand = %s" % sp.simplify(Bhand))
    print("   diff   = %s" % sp.simplify(Bsym - Bhand))
    print(flush=True)
