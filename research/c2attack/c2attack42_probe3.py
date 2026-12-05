"""C2ATTACK-42 probe 3.
 A. S_u table (required): beta x u grid, 500 log-concave cubic + 500 log-concave quartic,
    kernel 2CA-B^2 = A^2 (tau - sigma^2), sign; plus delta-curve data (s(u,+-1), a(u,+-1)).
 B. boundary envelope of S_u^norm: for each (beta,u), upper envelope tau_max(sigma) over a dense
    log-concave family (log-linear, affine, one-hinge, truncated exp); report max (tau-sigma^2).
 C. real powers G_m=(w+alpha)^m, m in [1,2]:  (i) K-check;  (ii) convexity in m of Phi_u.
 D. Turan for real powers: T((w+alpha)^m) and its convexity in m.
EST PEAK / time guard.
"""
import numpy as np, time
from numpy.polynomial.legendre import leggauss
from numpy.polynomial import chebyshev as Ch
from scipy.special import i0e, ive

t0 = time.time()
def guard():
    if time.time() - t0 > 195:
        print("TIME GUARD abort at %.1f s" % (time.time()-t0)); raise SystemExit(3)
print("EST PEAK: < 0.6 GB")

NQ = 800
xx, ww = leggauss(NQ)
ps = 0.5*np.pi*(xx+1.0)
wq = 0.5*np.pi*ww
cs, sn = np.cos(ps), np.sin(ps)

def lambdas(beta, u):
    sa = np.sqrt(max(0.0, 1.0-u*u))
    th = beta*sa*sn
    thc = np.cosh(th)
    ker = np.exp(beta*u*cs)*thc
    s = beta*(cs - (u*sn/sa)*np.tanh(th))
    a2 = (beta*beta*sn*sn*u*u/(sa*sa))/thc**2 - (beta*sn/(sa**3))*np.tanh(th)
    return ker, s, a2, sa

def triples(Gm, beta, u):
    ker, s, a2, sa = lambdas(beta, u)
    pref = 1.0/(np.pi*i0e(beta)*np.exp(beta))
    A = pref*(Gm @ (ker*wq))
    B = pref*(Gm @ (s*ker*wq))
    C = 0.5*pref*(Gm @ ((a2+s*s)*ker*wq))
    return A, B, C

# ------------------------------------------------------------------ A
print("\n=== A: S_u table: 500 log-concave cubic + 500 log-concave quartic ===")
ug = np.linspace(-1, 1, 801)
def sample(deg, n, seed):
    r = np.random.default_rng(seed); out = []; tries = 0
    while len(out) < n and tries < 400000:
        tries += 1
        c0 = r.uniform(0.6, 1.6); sc = r.choice([0.15, 0.3, 0.5, 0.8])
        co = np.array([c0]+[r.uniform(-1,1)*sc*c0*(0.5**k) for k in range(1, deg+1)])
        G = Ch.chebval(ug, co)
        if G.min() <= 1e-3: continue
        d1 = Ch.chebder(co); d2 = Ch.chebder(d1)
        if (Ch.chebval(ug,d2)*G - Ch.chebval(ug,d1)**2).max() > 1e-9*(G*G).max(): continue
        out.append(co)
    return np.array(out), tries
c3, t3 = sample(3, 500, 111)
c4, t4 = sample(4, 500, 222)
c3p = np.pad(c3, ((0,0),(0,1)))
Gm = Ch.chebval(cs, np.vstack([c3p, c4]).T)
print("  samples: %d cubic (tries %d) + %d quartic (tries %d);  min G on grid = %.3e"
      % (len(c3), t3, len(c4), t4, Gm.min()))

betas = [0.1, 1.0, 2.3, 10.0, 50.0]
us = [-0.9, -0.5, 0.0, 0.5, 0.9]
print("\n  beta    u     max(2CA-B^2)     #pos/1000   max(tau-sigma^2)   argmax(sigma,tau)        s(u,-1)      s(u,+1)")
tab = {}
for beta in betas:
    for u in us:
        A, B, C = triples(Gm, beta, u)
        viol = 2*C*A - B*B
        sig = B/A; tau = 2*C/A
        diff = tau - sig*sig
        i = int(np.argmax(diff))
        ker, s, a2, sa = lambdas(beta, u)
        tab[(beta,u)] = (float(viol.max()), int((viol > 1e-12).sum()), float(diff.max()))
        print("  %5.1f  %5.1f   %14.6e    %4d       %14.6e   (%9.5f,%9.5f)   %9.4f   %9.4f"
              % (beta, u, viol.max(), int((viol>1e-12).sum()), diff.max(), sig[i], tau[i],
                 s[np.argmin(cs)], s[np.argmax(cs)]))
    guard()
print("\n  global max over the 25 cells: 2CA-B^2 = %.6e ; tau-sigma^2 = %.6e"
      % (max(v[0] for v in tab.values()), max(v[2] for v in tab.values())))

# ------------------------------------------------------------------ B
print("\n=== B: upper envelope of S_u^norm at fixed sigma (dense log-concave family) ===")
# family: log-linear e^{kw}, affine 1+dw, one-hinge, truncated exponential
fam = []
kap = np.concatenate([np.linspace(-14,14,120), [0.0]])
for k in kap:
    fam.append(np.exp(k*cs))
for d in np.linspace(-0.98, 0.98, 99):
    fam.append(1.0+d*cs)
for k in np.linspace(-6, 6, 25):
    for t in np.linspace(-0.9, 0.9, 13):
        fam.append(np.where(cs < t, np.exp(k*(cs-t)), 1.0))
for k in np.linspace(-8, 8, 25):
    for a in np.linspace(-1, 0.85, 12):
        for b in np.linspace(-0.85, 1, 12):
            if b > a+0.08:
                fam.append(np.where((cs >= a) & (cs <= b), np.exp(k*(cs-a)), 0.0))
fam = np.array(fam)
print("  family size:", len(fam))
print("\n  beta    u    max(tau-sigma^2)   (argmax: sigma,tau)      argmax-family-index-of-3745")
env = {}
for beta in betas:
    for u in us:
        A, B, C = triples(fam, beta, u)
        sig = B/A; tau = 2*C/A
        d = tau - sig*sig
        i = int(np.argmax(d))
        env[(beta,u)] = float(d.max())
        print("  %5.1f  %5.1f   %14.6e   (%9.5f,%9.5f)     %d" % (beta, u, d.max(), sig[i], tau[i], i))
guard()

# ------------------------------------------------------------------ C
print("\n=== C: real powers (w+alpha)^m, m in [1,2] ===")
def logHpp_max(Gv, beta, Nc=170, uu=None):
    n = np.arange(Nc); r = ive(n, beta)/ive(0, beta)
    cf = np.array([(Gv*wq*np.cos(k*ps)).sum()/np.pi*(1.0 if k==0 else 2.0) for k in range(Nc)])
    cf = cf*r
    if uu is None:
        uu = np.cos(np.linspace(2e-3, np.pi-2e-3, 501))
    H = Ch.chebval(uu, cf); H1 = Ch.chebval(uu, Ch.chebder(cf)); H2 = Ch.chebval(uu, Ch.chebder(Ch.chebder(cf)))
    ok = H > 1e-13
    return float(np.max((H2*H-H1*H1)[ok]/np.maximum(H[ok]**2, 1e-300)))
ms = np.array([1.0, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6, 1.7, 1.8, 1.9, 2.0])
print("  Phi_u((w+alpha)^m) on the m-grid;  columns are u")
for beta in [0.5, 2.3, 10.0]:
    for alpha in [1.05, 1.5, 3.0]:
        for u in [-0.7, 0.0, 0.7]:
            sa = np.sqrt(1-u*u); th = beta*sa*sn
            n = np.arange(170); r = ive(n,beta)/ive(0,beta)
            vals = []
            for m in ms:
                Gv = (cs+alpha)**m
                cf = np.array([(Gv*wq*np.cos(k*ps)).sum()/np.pi*(1.0 if k==0 else 2.0) for k in range(170)])*r
                # evaluate at u only
                H = Ch.chebval(u, cf); H1 = Ch.chebval(u, Ch.chebder(cf)); H2 = Ch.chebval(u, Ch.chebder(Ch.chebder(cf)))
                # (log H)'' = (H2 H - H1^2)/H^2  (Chebyshev in u)
                vals.append((H2*H-H1*H1)/H**2)
            vals = np.array(vals)
            d2 = np.diff(vals, 2)
            print("    b=%4.1f a=%4.2f u=%4.1f  Phi(m=1)=%9.3e Phi(m=2)=%9.3e  max Phi=%9.3e  convex?%s"
                  % (beta, alpha, u, vals[0], vals[-1], vals.max(), "YES" if d2.min() > -1e-9 else "no  (min d2=%.1e)"%d2.min()))
        guard()
print("  global max of Phi over the (beta,alpha,m in[1,2]) grid: ", end="")
worst = -1e9; warg=None
for beta in [0.1, 0.5, 1.0, 2.3, 5.0, 10.0, 50.0]:
    for alpha in [1.02, 1.05, 1.1, 1.3, 1.5, 2.0, 3.0, 5.0]:
        for m in [1.0, 1.2, 1.35, 1.5, 1.65, 1.8, 2.0]:
            v = logHpp_max((cs+alpha)**m, beta)
            if v > worst: worst, warg = v, (beta, alpha, m)
    guard()
print("%.6e at (beta,alpha,m)=%s" % (worst, warg))

# ------------------------------------------------------------------ D
print("\n=== D: Turan for real powers: T((w+alpha)^m) and convexity in m ===")
def tur(Gv):
    g0 = (Gv*wq).sum()/np.pi
    g1 = (Gv*wq*cs).sum()/np.pi
    g2 = (Gv*wq*(2*cs*cs-1)).sum()/np.pi
    return g0*g2-g1*g1, g0
worst = -1e9
for alpha in [1.01, 1.02, 1.05, 1.1, 1.2, 1.5, 2.0, 3.0, 5.0, 10.0]:
    vals = []
    for m in ms:
        Tn, g0 = tur((cs+alpha)**m)
        vals.append(Tn/g0**2)
        if Tn/g0**2 > worst: worst, warg = Tn/g0**2, (alpha, m)
    vals = np.array(vals)
    print("  alpha=%5.2f  max T/g0^2 = %12.5e   T/g0^2 at m=1: %12.5e  m=2: %12.5e   d2min=%.2e"
          % (alpha, vals.max(), vals[0], vals[-1], np.diff(vals,2).min()))
guard()
print("  global max T/g0^2 over real powers:", worst, "at", warg)
print("\nDONE %.1f s" % (time.time()-t0))
