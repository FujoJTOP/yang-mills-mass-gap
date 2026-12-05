"""C2ATTACK-42 probe.
Parts:
 0. EST PEAK / time guard
 1. truncated von Mises: F = A1^2 - A0*A2 >= 0 on arcs?  (the beta^2-order residual class)
 2. random log-concave cubic/quartic: T(G) = Gbar*(T2G)bar - (wG)bar^2 <= 0?
 3. S_u triples (A,B,C) for the same family; violation 2CA - B^2 at beta,u grid
 4. truncated exponentials G = e^{lam w} 1_[a,b]: K-check 2CA - B^2 <= 0 (new 3-parameter family)
 5. collinearity of (s, a+s^2): is a+s^2 in span{1,s}? (multiplier identity test)
"""
import numpy as np, time
from numpy.polynomial.legendre import leggauss
from numpy.polynomial import chebyshev as Ch
from scipy.special import i0e

t0 = time.time()
def guard():
    if time.time() - t0 > 210:
        print("TIME GUARD abort at %.1fs" % (time.time() - t0)); raise SystemExit(3)
print("EST PEAK: < 0.2 GB")

NQ = 600
xx, ww = leggauss(NQ)
psi = 0.5 * np.pi * (xx + 1.0)
wpsi = 0.5 * np.pi * ww
cpsi = np.cos(psi)
spsi = np.sin(psi)

# ---------------------------------------------------------------- PART 1
print("\n=== PART 1: truncated von Mises, F = A1^2 - A0*A2  (want >= 0) ===")
p1s = np.linspace(0.0, np.pi, 33)[:-1]
kappas = [-100., -50., -20., -10., -5., -2., -1., -0.5, -0.2, 0.0,
          0.2, 0.5, 1., 2., 5., 10., 20., 50., 100.]
worst = (1e99, None); nneg = 0; tot = 0
for p1 in p1s:
    for p2 in p1s:
        if p2 <= p1 + 1e-9: continue
        m = (psi >= p1) & (psi <= p2)
        if m.sum() < 8: continue
        c = cpsi[m]; w = wpsi[m]
        for kap in kappas:
            if kap == 0.0:
                e = np.ones_like(c)
            else:
                arg = kap * c; e = np.exp(arg - arg.max())
            ew = e * w
            A0 = ew.sum(); A1 = (ew * c).sum(); A2 = (ew * (2*c*c - 1.)).sum()
            F = A1*A1 - A0*A2
            tot += 1
            if F < worst[0]: worst = (F, (round(p1,4), round(p2,4), kap))
            if F < -1e-12: nneg += 1
    guard()
print("gauss-leg evals:", tot, " F<0 count:", nneg, " min F:", worst)

# a finer/random test with random arcs
rng = np.random.default_rng(20261130)
worst2 = (1e99, None); nneg2 = 0
for _ in range(4000):
    p1, p2 = np.sort(rng.uniform(0, np.pi, 2))
    if p2 - p1 < 1e-3: continue
    m = (psi >= p1) & (psi <= p2)
    if m.sum() < 8: continue
    c = cpsi[m]; w = wpsi[m]
    kap = rng.choice([-1,1]) * 10**rng.uniform(-1, 2.3)
    arg = kap*c; e = np.exp(arg - arg.max())
    ew = e*w
    A0 = ew.sum(); A1 = (ew*c).sum(); A2 = (ew*(2*c*c-1.)).sum()
    F = A1*A1 - A0*A2
    if F < worst2[0]: worst2 = (F, (p1, p2, kap))
    if F < -1e-12: nneg2 += 1
    guard()
print("random arcs 4000: F<0:", nneg2, " min F:", worst2)

# ---------------------------------------------------------------- PART 2
print("\n=== PART 2: random log-concave cubic/quartic, T(G) <= 0 ? ===")
ug = np.linspace(-1., 1., 2001)

def sample(deg, nwant, seed):
    r = np.random.default_rng(seed)
    out = []; tries = 0
    while len(out) < nwant and tries < 200000:
        tries += 1
        c0 = r.uniform(0.6, 1.6)
        s = r.choice([0.15, 0.3, 0.5, 0.8])
        coef = np.array([c0] + [r.uniform(-1,1)*s*c0*(0.5**k) for k in range(1, deg+1)])
        G = Ch.chebval(ug, coef)
        if G.min() <= 1e-3: continue
        d1 = Ch.chebder(coef); d2 = Ch.chebder(d1)
        Gp = Ch.chebval(ug, d1); Gpp = Ch.chebval(ug, d2)
        lc = (Gpp*G - Gp*Gp)
        if lc.max() > 1e-9*(G*G).max(): continue
        out.append(coef)
    return np.array(out)

def triple_T(coefs):
    """coefs: (n,deg+1) cheb coefficients. Returns Tnum = (S0*S2 - S1^2) with unnormalised sums."""
    G = Ch.chebval(cpsi, coefs.T)      # (n,NQ)
    S0 = (G*wpsi).sum(axis=1)
    S1 = (G*(wpsi*cpsi)).sum(axis=1)
    S2 = (G*(wpsi*(2*cpsi*cpsi-1.))).sum(axis=1)
    return S0*S2 - S1*S1, G

for deg, n in [(3, 500), (4, 500)]:
    coefs = sample(deg, n, 12345+deg)
    Tnum, G = triple_T(coefs)
    # overline = (1/pi) sums; sign of T is sign of S0*S2 - S1^2
    print("deg", deg, "n", len(coefs), " T>0 count:", int((Tnum > 0).sum()),
          " max Tnum/pi^2:", float(Tnum.max()/np.pi**2))
    # also report the direct beta^2 check on a few betas via (log H)''/beta^2 -> T/Gbar^2
    if deg == 3:
        coefs3 = coefs
    else:
        coefs4 = coefs
    guard()

# ---------------------------------------------------------------- PART 3
print("\n=== PART 3: S_u triples, violation 2CA-B^2 (log-concave cubic+quartic) ===")
betas = [0.1, 1.0, 2.3, 10.0, 50.0]
us = [-0.9, -0.5, 0.0, 0.5, 0.9]
allcoefs = np.vstack([np.pad(coefs3, ((0,0),(0,1))), coefs4])
Gm = Ch.chebval(cpsi, allcoefs.T)          # (1000,NQ)

print(" beta   u      max(2CA-B^2)   max(y-x^2)   argmax-sample  median(y-x^2)")
store = {}
for beta in betas:
    I0 = i0e(beta)*np.exp(beta)
    pref = 1.0/(np.pi*I0)
    for u in us:
        sa = np.sqrt(max(0.0, 1.0-u*u))
        th = beta*sa*spsi
        thc = np.cosh(th)
        ker = np.exp(beta*u*cpsi)*thc
        sarr = beta*(cpsi - (u*spsi/sa)*np.tanh(th)) if sa > 1e-12 else beta*cpsi
        if sa > 1e-12:
            aarr = (beta*beta*spsi*spsi*u*u/(sa*sa))/thc**2 - (beta*spsi/sa**3)*np.tanh(th)
        else:
            aarr = np.zeros_like(cpsi)
        A = pref*(Gm@(ker*wpsi))
        B = pref*(Gm@(sarr*ker*wpsi))
        C = 0.5*pref*(Gm@((aarr+sarr*sarr)*ker*wpsi))
        viol = 2*C*A - B*B
        x = B/A; y = 2*C/A
        diff = y - x*x
        i = int(np.argmax(diff))
        store[(beta,u)] = (float(diff.max()), float(np.median(diff)), float(np.min(diff)))
        print(" %5.1f  %4.1f   %12.4e  %12.4e   %5d          %12.4e"
              % (beta, u, float(viol.max()), float(diff.max()), i, float(np.median(diff))))
    guard()

print("\n(2CA-B^2 max over all 25 cells): %.6e" % max(v[0] for v in store.values()))
print("worst (y-x^2) cells:", sorted([(v[0], k) for k,v in store.items()])[-3:])

# ---------------------------------------------------------------- PART 4
print("\n=== PART 4: truncated exponentials e^{lam w}1_[a,b]: 2CA-B^2 <=0 ? ===")
lams = [-16., -8., -4., -2., -1., 0., 1., 2., 4., 8., 16.]
aa = np.linspace(-1.0, 0.8, 10)
bb = np.linspace(-0.8, 1.0, 10)
Glist = []
params = []
for lam in lams:
    for a in aa:
        for b in bb:
            if b <= a + 0.08: continue
            Glist.append(np.where((cpsi >= a) & (cpsi <= b), np.exp(lam*cpsi), 0.0))
            params.append((lam, a, b))
Gt = np.array(Glist)            # (nG,NQ)
print("nG =", len(Gt))
worst4 = (1e99, None); pos4 = 0; tot4 = 0
for beta in betas:
    I0 = i0e(beta)*np.exp(beta); pref = 1.0/(np.pi*I0)
    for u in us:
        sa = np.sqrt(max(0.0, 1.0-u*u))
        th = beta*sa*spsi; thc = np.cosh(th)
        ker = np.exp(beta*u*cpsi)*thc
        if sa > 1e-12:
            sarr = beta*(cpsi - (u*spsi/sa)*np.tanh(th))
            aarr = (beta*beta*spsi*spsi*u*u/(sa*sa))/thc**2 - (beta*spsi/sa**3)*np.tanh(th)
        else:
            sarr = beta*cpsi; aarr = np.zeros_like(cpsi)
        A = pref*(Gt@(ker*wpsi)); B = pref*(Gt@(sarr*ker*wpsi))
        C = 0.5*pref*(Gt@((aarr+sarr*sarr)*ker*wpsi))
        viol = 2*C*A - B*B
        tot4 += len(Gt)
        imax = int(np.argmax(viol))
        if viol[imax] > worst4[0]: worst4 = (float(viol[imax]), (beta, u, params[imax]))
        pos4 += int((viol > 1e-10).sum())
    guard()
print("truncated-exp evals:", tot4, " violations:", pos4, " worst:", worst4)

# ---------------------------------------------------------------- PART 5
print("\n=== PART 5: multiplier identity a+s^2 = alpha + gamma*s possible? ===")
for beta in [0.1, 2.3, 10.]:
    for u in us:
        sa = np.sqrt(max(0.0, 1.0-u*u))
        th = beta*sa*spsi; thc = np.cosh(th)
        if sa > 1e-12:
            sarr = beta*(cpsi - (u*spsi/sa)*np.tanh(th))
            aarr = (beta*beta*spsi*spsi*u*u/(sa*sa))/thc**2 - (beta*spsi/sa**3)*np.tanh(th)
        else:
            continue
        h = aarr + sarr*sarr
        # fit h = alpha + gamma s
        X = np.vstack([np.ones_like(sarr), sarr]).T
        coef, *_ = np.linalg.lstsq(X, h, rcond=None)
        resid = h - X@coef
        scale = h.max() - h.min()
        print(" beta=%4.1f u=%5.1f  resid/range = %.3e  gamma=%.4f" %
              (beta, u, np.abs(resid).max()/max(scale,1e-30), coef[1]))
    guard()
print("\nDONE in %.1fs" % (time.time()-t0))
