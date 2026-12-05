"""C2ATTACK-42 probe 2: the beta^2 order (Turan) for log-concave G, and the extremal shapes.

Parts
  A. identity check:  T(G) = g0*g2 - g1^2  vs  lim_{beta->0} (log T_beta G)'' * Gbar^2 / beta^2
  B. T(G) <= 0 on a large log-concave zoo (random polynomials, piecewise-loglinear hinges,
     truncated exponentials, hinge exponentials).  Find the shape that comes closest to 0.
  C. the constrained extremal problem: for fixed mean c, max Var_mu(W); compare with (1-c^2)/2.
  D. real powers (w+alpha)^m, m in [1,2]: K-check on a beta grid (numerical), and
     the Holder/Jensen sandwich.
Memory: EST PEAK printed; time guard 200 s.
"""
import numpy as np, time
from numpy.polynomial.legendre import leggauss
from numpy.polynomial import chebyshev as Ch
from scipy.special import i0e, ive

t0 = time.time()
def guard():
    if time.time() - t0 > 195:
        print("TIME GUARD abort at %.1f s" % (time.time() - t0)); raise SystemExit(3)
print("EST PEAK: < 0.4 GB")

# ---------------------------------------------------------------- quadrature in psi
NQ = 900
xx, ww = leggauss(NQ)
psi = 0.5 * np.pi * (xx + 1.0)
wpsi = 0.5 * np.pi * ww
cpsi = np.cos(psi)
spsi = np.sin(psi)
T2 = 2.0 * cpsi * cpsi - 1.0

def moments(Gmat):
    """Gmat: (n,NQ) values of G(cos psi).  Returns g0,g1,g2 = overline(G T_n)."""
    g0 = (Gmat * wpsi).sum(axis=-1) / np.pi
    g1 = (Gmat * (wpsi * cpsi)).sum(axis=-1) / np.pi
    g2 = (Gmat * (wpsi * T2)).sum(axis=-1) / np.pi
    return g0, g1, g2

def Turan(Gmat):
    g0, g1, g2 = moments(Gmat)
    return g0 * g2 - g1 * g1, g0, g1, g2

# ---------------------------------------------------------------- A
print("\n=== A: identity  T(G) = g0 g2 - g1^2  vs  beta->0 limit of (log T_beta G)'' Gbar^2/beta^2 ===")
def Tbeta_coeffs(coef, beta):
    """T_beta G for G = sum coef_n T_n : coefficients coef_n * r_n."""
    n = np.arange(len(coef)); r = ive(n, beta) / ive(0, beta)
    return coef * r

def logHpp(coef, beta, NQ2=1200):
    yy, wq = leggauss(NQ2); ps = 0.5*np.pi*(yy+1.0)
    c = np.cos(ps)
    cf = Tbeta_coeffs(coef, beta)
    H = Ch.chebval(c, cf)
    H1 = Ch.chebval(c, Ch.chebder(cf))
    H2 = Ch.chebval(c, Ch.chebder(Ch.chebder(cf)))
    return H2*H - H1*H1, H*H, ps, c

tests = {
 "e^{0.7w}":     None,
 "1":            np.array([1.0]),
 "(1+0.5w)^2":   np.array([1.25, 1.0, 0.25]),
 "(1+0.7w)(2-0.5w)": None,
 "(w+1.3)^1.5":  None,
}
# build via sampling for the non-polynomial ones
Gfun = {
 "e^{0.7w}":  lambda w: np.exp(0.7*w),
 "1":         lambda w: np.ones_like(w),
 "(1+0.5w)^2":lambda w: (1+0.5*w)**2,
 "(1+0.7w)(2-0.5w)": lambda w: (1+0.7*w)*(2-0.5*w),
 "(w+1.3)^1.5": lambda w: (w+1.3)**1.5,
}
for name, f in Gfun.items():
    Gv = f(cpsi)
    Tc, g0, g1, g2 = Turan(Gv)
    # chebyshev coeffs of G by DCT on the same points is inconsistent; use direct projection
    cf = np.array([ (Gv*wpsi*(np.cos(n*psi))).sum()/np.pi * (1.0 if n==0 else 2.0) for n in range(12)])
    out = []
    for beta in [1e-2, 5e-3, 2e-3]:
        H2H, HH, ps, c = logHpp(cf, beta)
        # (log H)'' at u=cos psi ; average value at psi=pi/2 (u=0)
        i0_ = np.argmin(np.abs(ps-np.pi/2))
        val = H2H[i0_]/HH[i0_]
        out.append(val/beta**2 * (g0**2))
    print("  %-22s  T=%.9e   beta^2-limit: %s" % (name, Tc, " ".join("%.9e" % o for o in out)))
guard()

# ---------------------------------------------------------------- B
print("\n=== B: T(G) <= 0 on the log-concave zoo ===")
rng = np.random.default_rng(42)
def rand_logconcave_poly(deg, n, seed):
    r = np.random.default_rng(seed); out = []
    ug = np.linspace(-1, 1, 401)
    tries = 0
    while len(out) < n and tries < 400000:
        tries += 1
        c0 = r.uniform(0.5, 2.0); s = r.choice([0.15,0.3,0.5,0.8])
        co = np.array([c0]+[r.uniform(-1,1)*s*c0*(0.5**k) for k in range(1,deg+1)])
        G = Ch.chebval(ug, co)
        if G.min() <= 1e-4: continue
        d1 = Ch.chebder(co); d2 = Ch.chebder(d1)
        if (Ch.chebval(ug,d2)*G - Ch.chebval(ug,d1)**2).max() > 1e-8*(G*G).max(): continue
        out.append(co)
    return np.array(out), tries

def piecewise_loglinear(n, seed):
    """psi = a + b w - sum m_j (w-t_j)_+ , m_j>=0  -> log-concave; return G values."""
    r = np.random.default_rng(seed); out = []
    for _ in range(n):
        K = r.integers(1, 5)
        t = np.sort(r.uniform(-1, 1, K))
        m = 10**r.uniform(-1.2, 1.2, K)
        b = r.uniform(-6, 6)
        a = r.uniform(-1, 1)
        ps = a + b*(cpsi+1) - sum(m[j]*np.maximum(cpsi-t[j],0) for j in range(K))
        out.append(np.exp(ps - ps.max()))
    return np.array(out)

res = {}
for deg in [3, 4, 6]:
    co, tries = rand_logconcave_poly(deg, 500, 1000+deg)
    Gm = Ch.chebval(cpsi, co.T)
    Tn, g0, g1, g2 = Turan(Gm)
    i = int(np.argmax(Tn/g0**2))
    print("  random log-concave deg %d: n=%d (tries %d)  T>0: %d   max T/g0^2 = %.3e  (min %.3e)"
          % (deg, len(co), tries, int((Tn > 1e-12).sum()), Tn[i]/g0[i]**2, (Tn/g0**2).min()))
    res[('poly', deg)] = Tn/g0**2
    guard()

Gm = piecewise_loglinear(1500, 7)
Tn, g0, g1, g2 = Turan(Gm)
print("  piecewise log-linear (hinges, K<=4): n=%d  T>0: %d  max T/g0^2 = %.3e  min %.3e"
      % (len(Gm), int((Tn > 1e-12).sum()), (Tn/g0**2).max(), (Tn/g0**2).min()))
res['hinge'] = Tn/g0**2
guard()

# two-piece exponentials (one hinge) and truncated exponentials
lams1 = np.linspace(-8, 8, 33); lams2 = np.linspace(-8, 8, 33)
tt = np.linspace(-0.95, 0.95, 19)
Glist = []
for l1 in lams1:
    for l2 in lams2:
        if l2 > l1: continue
        for t in tt:
            G = np.where(cpsi < t, np.exp(l1*(cpsi-t)), np.exp(l2*(cpsi-t)))
            Glist.append(G)
Gm = np.array(Glist)
Tn, g0, g1, g2 = Turan(Gm)
print("  one-hinge exponentials e^{s(w-t)} (s1>=s2, 2 pieces): n=%d  T>0: %d  max T/g0^2 = %.3e"
      % (len(Gm), int((Tn > 1e-12).sum()), (Tn/g0**2).max()))
res['hinge2'] = Tn/g0**2
guard()

Glist = []
for lam in np.linspace(-20, 20, 41):
    for a in np.linspace(-1, 0.9, 13):
        for b in np.linspace(-0.9, 1, 13):
            if b <= a+0.05: continue
            Glist.append(np.where((cpsi >= a) & (cpsi <= b), np.exp(lam*(cpsi-a)), 0.0))
Gm = np.array(Glist)
Tn, g0, g1, g2 = Turan(Gm)
print("  truncated exponentials 1_[a,b]e^{lam(w-a)}: n=%d  T>0: %d  max T/g0^2 = %.3e"
      % (len(Gm), int((Tn > 1e-12).sum()), (Tn/g0**2).max()))
res['trunc'] = Tn/g0**2
guard()

# ---------------------------------------------------------------- C
print("\n=== C: constrained extremal: given mean c, how large can Var_mu(W) be? ===")
print("    bound to test:  Var <= (1-c^2)/2   (equivalently T<=0)")
def stats(Gm):
    g0, g1, g2 = moments(Gm)
    m0 = g0
    c = g1 / g0
    m2 = (g0 + g2) / 2.0 / g0          # E_mu[w^2]
    return c, m2 - c*c, 2*m2 - c*c - 1.0   # mean, Var, (T/g0^2)

rows = []
for key, arr in res.items():
    pass
# assemble all sampled families again (cheap): reuse the last three Gm sets
# scan two-piece exponentials finely for the extremal curve
best = {}
for l1 in np.linspace(-14, 14, 57):
    for l2 in np.linspace(-14, 14, 57):
        if l2 > l1: continue
        for t in tt:
            G = np.where(cpsi < t, np.exp(l1*(cpsi-t)), np.exp(l2*(cpsi-t)))
            c, var, Tn_ = stats(G)
            k = round(c, 2)
            if k not in best or Tn_ > best[k][0]: best[k] = (Tn_, var, (l1,l2,t))
guard()
print("  c      max T/g0^2 (two-piece exp)   (1-c^2)/2 - Var  >=?   argmax")
for k in sorted(best):
    if abs(k) <= 0.9:
        Tn_, var, par = best[k]
        print("  %5.2f   %14.6e                %14.6e        %s" % (k, Tn_, (1-k*k)/2-var, par))
guard()

# ---------------------------------------------------------------- D
print("\n=== D: real powers (w+alpha)^m, m in [1,2]: K-check (log T_beta G)'' <= 0 ? ===")
betas = [0.1, 1.0, 2.3, 10.0, 50.0]
def max_logHpp(Gv, beta):
    """max over u in (-1,1) of (log T_beta G)'' ; Gv given on the psi grid."""
    n = np.arange(NQ); r = ive(n, beta)/ive(0, beta)
    # cheb coeffs of G from the psi grid (DCT-I style via projection, n up to 120)
    Nc = 160
    cf = np.array([(Gv*wpsi*np.cos(k*psi)).sum()/np.pi*(1.0 if k==0 else 2.0) for k in range(Nc)])
    cf *= r
    uu = np.cos(np.linspace(1e-4, np.pi-1e-4, 601))
    H = Ch.chebval(uu, cf); H1 = Ch.chebval(uu, Ch.chebder(cf)); H2 = Ch.chebval(uu, Ch.chebder(Ch.chebder(cf)))
    ok = H > 1e-14
    return float(np.max((H2*H-H1*H1)[ok]/np.maximum(H[ok]**2,1e-300)))

worst = (-1e9, None)
for alpha in [1.02, 1.1, 1.3, 2.0, 5.0]:
    for m in [1.0, 1.2, 1.4, 1.5, 1.6, 1.8, 2.0]:
        Gv = (cpsi+alpha)**m
        for beta in [0.1, 1.0, 2.3]:
            v = max_logHpp(Gv, beta)
            if v > worst[0]: worst = (v, (alpha, m, beta))
print("  max over alpha,m in [1,2], beta in {0.1,1,2.3} : %.6e  at %s" % worst)
for beta in betas[:4]:
    v = max(max_logHpp((cpsi+a)**m, beta) for a in [1.05,1.2,2.0] for m in [1.25,1.5,1.75])
    print("  beta=%5.1f   max over the real-power grid: %.6e" % (beta, v))
guard()

# Holder sandwich check: T_beta(G_m) <= (T_beta G_1)^{2-m}(T_beta G_2)^{m-1}
print("\n  Holder sandwich (must be <=0 violation of cos-concavity of the MAJORANT):")
for beta in [0.5, 2.3, 10.0]:
    for alpha in [1.05, 1.5, 3.0]:
        n = np.arange(NQ); r = ive(n, beta)/ive(0, beta)
        Nc = 200
        def coeffs(Gv):
            cf = np.array([(Gv*wpsi*np.cos(k*psi)).sum()/np.pi*(1.0 if k==0 else 2.0) for k in range(Nc)])
            return cf*r
        uu = np.cos(np.linspace(1e-4, np.pi-1e-4, 801))
        c1 = coeffs(cpsi+alpha); c2 = coeffs((cpsi+alpha)**2)
        H1 = Ch.chebval(uu, c1); H2 = Ch.chebval(uu, c2)
        for m in [1.25, 1.5, 1.75]:
            maj = H1**(2-m)*H2**(m-1)
            d2 = np.gradient(np.gradient(np.log(maj), uu), uu)
            print("    beta=%4.1f alpha=%4.2f m=%.2f   max (log majorant)'' = %9.3e" % (beta, alpha, m, d2.max()))
            break
        break
    break
guard()
print("\nDONE %.1f s" % (time.time()-t0))
