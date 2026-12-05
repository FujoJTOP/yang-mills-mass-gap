"""C2ATTACK-42 probe 4 (corrections + remaining checks).
 A'. S_u upper envelope over a LOG-CONCAVE-ONLY dense family (probe3 part B was polluted by
     non-log-concave one-hinges).  Kernel 2CA-B^2 and tau-sigma^2.
 B'. delta curve: sigma range, tau-sigma^2 = a(u,w) <= 0, endpoints (+-beta, beta^2) at u=0.
 C'. real powers: monotonicity in m of Phi_u((w+alpha)^m) on [1,2]  (first differences).
 D'. Holder majorant (log)'' check at several (beta,alpha,m).
"""
import numpy as np, time
from numpy.polynomial.legendre import leggauss
from numpy.polynomial import chebyshev as Ch
from scipy.special import i0e, ive

t0 = time.time()
def guard():
    if time.time()-t0 > 195:
        print("TIME GUARD abort %.1f s" % (time.time()-t0)); raise SystemExit(3)
print("EST PEAK: < 0.6 GB")

NQ = 800
xx, ww = leggauss(NQ)
ps = 0.5*np.pi*(xx+1.0); wq = 0.5*np.pi*ww
cs, sn = np.cos(ps), np.sin(ps)

def lambdas(beta, u):
    sa = np.sqrt(max(0.0, 1.0-u*u)); th = beta*sa*sn; thc = np.cosh(th)
    ker = np.exp(beta*u*cs)*thc
    s = beta*(cs - (u*sn/sa)*np.tanh(th))
    a2 = (beta*beta*sn*sn*u*u/(sa*sa))/thc**2 - (beta*sn/(sa**3))*np.tanh(th)
    return ker, s, a2

def triples(Gm, beta, u):
    ker, s, a2 = lambdas(beta, u)
    pref = 1.0/(np.pi*i0e(beta)*np.exp(beta))
    A = pref*(Gm @ (ker*wq)); B = pref*(Gm @ (s*ker*wq))
    C = 0.5*pref*(Gm @ ((a2+s*s)*ker*wq))
    return A, B, C

# ---------- log-concave-only family
fam = []
tags = []
for k in np.linspace(-16, 16, 161):
    fam.append(np.exp(k*cs)); tags.append("loglin %.2f" % k)
for d in np.linspace(-0.99, 0.99, 199):
    fam.append(1.0+d*cs); tags.append("affine %.2f" % d)
for k1 in np.linspace(-8, 8, 33):
    for k2 in np.linspace(-8, 8, 33):
        if k2 > k1: continue
        for t in np.linspace(-0.95, 0.95, 13):
            G = np.where(cs < t, np.exp(k1*(cs-t)), np.exp(k2*(cs-t)))
            fam.append(G); tags.append("hinge %.1f %.1f %.2f" % (k1,k2,t))
for k in np.linspace(-12, 12, 25):
    for a in np.linspace(-1, 0.85, 11):
        for b in np.linspace(-0.85, 1, 11):
            if b > a+0.08:
                fam.append(np.where((cs >= a) & (cs <= b), np.exp(k*(cs-a)), 0.0))
                tags.append("trunc %.1f %.2f %.2f" % (k,a,b))
fam = np.array(fam); tags = np.array(tags)
print("log-concave-only family size:", len(fam))

betas = [0.1, 1.0, 2.3, 10.0, 50.0]; us = [-0.9, -0.5, 0.0, 0.5, 0.9]
print("\n=== A': max over the log-concave-only family of 2CA-B^2 and tau-sigma^2 ===")
print("  beta    u    max(2CA-B^2)      max(tau-sigma^2)    argmax tag")
worstA = -1e9; worstB = -1e9
for beta in betas:
    for u in us:
        A,B,C = triples(fam, beta, u)
        v = 2*C*A-B*B; sig = B/A; tau = 2*C/A; d = tau-sig*sig
        i = int(np.argmax(v))
        worstA = max(worstA, float(v.max())); worstB = max(worstB, float(d.max()))
        print("  %5.1f  %5.1f  %14.6e   %14.6e   %s" % (beta,u,v.max(),d.max(),tags[int(np.argmax(d))]))
    guard()
print("  GLOBAL: max 2CA-B^2 = %.6e ; max tau-sigma^2 = %.6e" % (worstA, worstB))

print("\n=== A'': does the affine family sit on the parabola?  (it must NOT: equality face = const) ===")
for beta in [0.5, 2.3, 10.0]:
    for u in [-0.7, 0.0, 0.7]:
        r1 = ive(1,beta)/ive(0,beta)
        for d in [0.0, 0.5, 0.9]:
            G = 1.0+d*cs
            A,B,C = triples(G[np.newaxis,:], beta, u)
            sig = B[0]/A[0]; tau = 2*C[0]/A[0]
            phi = (2*C[0]*A[0]-B[0]*B[0])/A[0]**2
            exact = -d*d*r1*r1/(1+d*r1*u)**2
            print("    b=%4.1f u=%4.1f d=%.1f  tau-sigma^2=%12.5e   exact -d^2r1^2/(1+dr1u)^2=%12.5e"
                  % (beta,u,d,tau-sig*sig,exact))
    guard()

print("\n=== B': delta curve  w |-> (s(u,w), a(u,w)+s(u,w)^2) ===")
for beta in [0.1, 2.3, 10.0]:
    for u in [-0.9, 0.0, 0.9]:
        ker,s,a2 = lambdas(beta,u)
        sig = s; tau = a2+s*s; d = tau-sig*sig   # = a2 <= 0
        i = int(np.argmax(sig)); j = int(np.argmin(sig))
        print("    b=%5.1f u=%5.1f  sigma in [%8.4f, %8.4f]  max(tau-sigma^2)=%12.4e (=max a)  a at w=+-1: %.1e %.1e"
              % (beta,u,sig[j],sig[i],d.max(),a2[0],a2[-1]))
    guard()

print("\n=== C': real powers, monotonicity in m of Phi_u((w+alpha)^m) on [1,2] ===")
ms = np.linspace(1.0, 2.0, 11)
def phi_at(Gv, beta, u):
    n = np.arange(200); r = ive(n,beta)/ive(0,beta)
    cf = np.array([(Gv*wq*np.cos(k*ps)).sum()/np.pi*(1.0 if k==0 else 2.0) for k in range(200)])*r
    H = Ch.chebval(u,cf); H1 = Ch.chebval(u,Ch.chebder(cf)); H2 = Ch.chebval(u,Ch.chebder(Ch.chebder(cf)))
    return (H2*H-H1*H1)/H**2
bad = 0; tot = 0; worstdiff = -1e9
for beta in [0.1, 0.5, 2.3, 10.0, 50.0]:
    for alpha in [1.02, 1.05, 1.2, 1.5, 2.0, 3.0, 5.0, 10.0]:
        for u in [-0.8, -0.4, 0.0, 0.4, 0.8]:
            vals = np.array([phi_at((cs+alpha)**m, beta, u) for m in ms])
            dm = np.diff(vals)
            tot += 1
            if dm.max() > 1e-10:   # not non-increasing
                bad += 1
                if dm.max() > worstdiff: worstdiff = dm.max(); warg=(beta,alpha,u,vals)
    guard()
print("  cells: %d ; non-monotone: %d ; largest increase: %.3e %s" % (tot,bad,worstdiff, warg[:3] if bad else ""))

print("\n=== D': Holder majorant B_m=(T_b G_1)^{2-m}(T_b G_2)^{m-1}; is log(B_m) concave in u? ===")
uu = np.cos(np.linspace(3e-3, np.pi-3e-3, 901))
for beta in [0.5, 2.3, 10.0]:
    for alpha in [1.05, 1.5, 3.0]:
        n = np.arange(200); r = ive(n,beta)/ive(0,beta)
        def co(Gv):
            return np.array([(Gv*wq*np.cos(k*ps)).sum()/np.pi*(1.0 if k==0 else 2.0) for k in range(200)])*r
        H1 = Ch.chebval(uu, co(cs+alpha)); H2 = Ch.chebval(uu, co((cs+alpha)**2))
        for m in [1.25, 1.5, 1.75]:
            maj = H1**(2-m)*H2**(m-1)
            L = np.log(maj)
            d2 = np.gradient(np.gradient(L, uu), uu)
            print("    beta=%4.1f alpha=%4.2f m=%.2f   max (log majorant)'' = %10.3e" % (beta,alpha,m,d2.max()))
        break
    break
guard()
print("\nDONE %.1f s" % (time.time()-t0))
