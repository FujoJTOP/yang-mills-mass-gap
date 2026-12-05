# c2attack16_diag.py -- diagnostics for M6 high-beta: quadrature convergence, f'' sign, Miller check
import numpy as np
from mpmath import mp, mpf, exp, sin, cos, besseli, pi as MPI

mp.dps = 60
NMAX = 90

def build_P(NQ):
    x, w = np.polynomial.legendre.leggauss(NQ)
    th = 0.5*np.pi*(x+1.0)
    wt = 0.5*np.pi*w
    nvec = np.arange(1, NMAX+2, dtype=float)
    P = np.sin(np.outer(nvec, th))/np.sin(th)
    return P, th, wt

def ive_ratios(beta, N, M=None):
    beta = mpf(repr(float(beta)))
    if M is None: M = N + 100
    f = [mpf(0)]*(M+3)
    f[M] = mpf(1)
    for n in range(M, 0, -1):
        f[n-1] = f[n+1] + (2*n/beta)*f[n]
    return [f[n]/f[1] for n in range(0, N+3)]

def m6_fp(beta, b, NQ=400):
    P, th, wt = build_P(NQ)
    g = ive_ratios(beta, NMAX)
    gp = [mpf(0)]*(NMAX+3)
    for n in range(0, NMAX+2):
        lo = g[n-1] if n >= 1 else mpf(0)
        gp[n] = (lo+g[n+1])/2 - g[n]
    cs = []; dcs = []
    for n in range(1, NMAX+1):
        rho = n*g[n]
        drho = n*(gp[n] - g[n]*gp[1])
        cs.append(rho**(b*b) * mpf(n)**(1-b*b))
        dcs.append(mpf(b*b)*rho**(b*b-1)*drho*mpf(n)**(1-b*b))
    tot = mpf(0)
    for j in range(NQ):
        s = float(np.sin(th[j]))
        w = mpf(0); dw = mpf(0)
        for i in range(NMAX):
            ch = P[i, j]
            w += cs[i]*ch
            dw += dcs[i]*ch
        tot += mpf(repr(float(wt[j])))*(dw/w)*mpf(repr(float(np.cos(th[j]))))*mpf(repr(float(s*s)))
    return (8/MPI)*tot

# 1) Miller vs direct besseli ratios
print("=== Miller vs direct besseli: beta=20, g[n]=ive(n)/ive(1) ===")
g = ive_ratios(20.0, 20)
for n in (1,2,3,5,10,20):
    direct = (besseli(n, mpf(20))*exp(mpf(-20)))/(besseli(1, mpf(20))*exp(mpf(-20)))
    print("  n=%2d  Miller=%s  direct=%s  rel=%.2e" % (n, mp.nstr(g[n],15), mp.nstr(direct,15), float(abs(g[n]-direct)/direct)))

# 2) quadrature convergence at beta=20,14, b=2
print("=== quadrature convergence (b=2) ===")
for beta in (14.0, 20.0):
    vals = []
    for NQ in (120, 240, 400, 800, 1600):
        vals.append(m6_fp(beta, 2, NQ))
    print("  beta=%.0f :" % beta)
    for NQ, v in zip((120,240,400,800,1600), vals):
        print("    NQ=%4d f'=%s" % (NQ, mp.nstr(v, 18)))

# 3) local behavior f'(20+-h)
print("=== local derivative at beta=20,14 (b=2), h=1e-3 and 1e-2 ===")
for beta in (14.0, 20.0):
    for h in (1e-2, 1e-3, 1e-4):
        d = (m6_fp(beta+h,2) - m6_fp(beta-h,2))/(2*h)
        d2 = (m6_fp(beta+h,2) - 2*m6_fp(beta,2) + m6_fp(beta-h,2))/(h*h)
        print("  beta=%.0f h=%.0e : f''(central)=%s  f''(3pt)=%s" % (beta, h, mp.nstr(d, 8), mp.nstr(d2, 8)))
print("DONE")
