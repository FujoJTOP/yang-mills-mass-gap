# c2attack16_m6_large.py -- M6 f'(beta) for large beta: does it overshoot the Laplace limit?
import numpy as np
from mpmath import mp, mpf, exp, sin, cos, pi as MPI

mp.dps = 120
NMAX = 90
NQ = 600
_x, _w = np.polynomial.legendre.leggauss(NQ)
th_np = 0.5*np.pi*(_x+1.0); wt_np = 0.5*np.pi*_w
P = np.sin(np.outer(np.arange(1, NMAX+2, dtype=float), th_np))/np.sin(th_np)
costh = [mpf(repr(float(c))) for c in np.cos(th_np)]
sin2 = [mpf(repr(float(s*s))) for s in np.sin(th_np)]
wt = [mpf(repr(float(w))) for w in wt_np]

def ive_ratios(beta, N, M=None):
    beta = mpf(repr(float(beta)))
    if M is None: M = N + 140
    f = [mpf(0)]*(M+3)
    f[M] = mpf(1)
    for n in range(M, 0, -1):
        f[n-1] = f[n+1] + (2*n/beta)*f[n]
    return [f[n]/f[1] for n in range(0, N+3)]

def m6_fp(beta, b):
    g = ive_ratios(beta, NMAX)
    gp = [mpf(0)]*(NMAX+3)
    for n in range(0, NMAX+2):
        lo = g[n-1] if n >= 1 else mpf(0)
        gp[n] = (lo+g[n+1])/2 - g[n]
    cs = []; dcs = []
    for n in range(1, NMAX+1):
        rho = n*g[n]
        drho = n*(gp[n] - g[n]*gp[1])
        cs.append(rho**(b*b)*mpf(n)**(1-b*b))
        dcs.append(mpf(b*b)*rho**(b*b-1)*drho*mpf(n)**(1-b*b))
    tot = mpf(0)
    for j in range(NQ):
        w = mpf(0); dw = mpf(0)
        for i in range(NMAX):
            ch = P[i, j]
            w += cs[i]*ch; dw += dcs[i]*ch
        if w <= 0: raise RuntimeError("w<=0")
        tot += wt[j]*(dw/w)*costh[j]*sin2[j]
    return (8/MPI)*tot

def limit_pi_phi(b):
    s = mpf(1)/mpf(b)**2
    return (16/MPI)*sin(MPI*s)/((1-s*s)*(9-s*s))

for b in (2,3,4):
    lim = limit_pi_phi(b)
    print("=== b=%d  limit=%s ===" % (b, mp.nstr(lim, 20)))
    for beta in (20.0, 25.0, 30.0, 40.0, 60.0, 100.0):
        fp = m6_fp(beta, b)
        print("  beta=%6.1f f'=%s  gap=%s" % (beta, mp.nstr(fp, 16), mp.nstr(lim-fp, 6)))
print("DONE")
