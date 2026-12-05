# c2attack16_m6_check.py -- independent check of the M6 overshoot: f vs f', quadrature, large beta
import numpy as np
from mpmath import mp, mpf, sin, cos, log, pi as MPI

mp.dps = 100
NMAX = 100

def setup(NQ):
    x, w = np.polynomial.legendre.leggauss(NQ)
    th = 0.5*np.pi*(x+1.0)
    wt = 0.5*np.pi*w
    C = [mpf(repr(float(v))) for v in np.cos(th)]
    S2 = [mpf(repr(float(v))) for v in np.sin(th)**2]
    W = [mpf(repr(float(v))) for v in wt]
    CHI = []
    for j in range(NQ):
        c = C[j]
        v = [mpf(1), 2*c]
        for n in range(3, NMAX+1):
            v.append(2*c*v[n-2] - v[n-3])
        CHI.append(v)
    return dict(NQ=NQ, C=C, S2=S2, W=W, CHI=CHI)

def ive_ratios(beta, N, M=None):
    beta = mpf(repr(float(beta)))
    if M is None: M = N + 140
    f = [mpf(0)]*(M+3)
    f[M] = mpf(1)
    for n in range(M, 0, -1):
        f[n-1] = f[n+1] + (2*n/beta)*f[n]
    return [f[n]/f[1] for n in range(0, N+3)]

def coeffs(beta, b):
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
    return cs, dcs

def fval(S, beta, b):
    cs, _ = coeffs(beta, b)
    tot = mpf(0)
    for j in range(S['NQ']):
        v = S['CHI'][j]
        w = mpf(0)
        for i in range(NMAX):
            w += cs[i]*v[i]
        if w <= 0: raise RuntimeError("w<=0")
        tot += S['W'][j]*log(w)*S['C'][j]*S['S2'][j]
    return (8/MPI)*tot

def fpval(S, beta, b):
    cs, dcs = coeffs(beta, b)
    tot = mpf(0)
    for j in range(S['NQ']):
        v = S['CHI'][j]
        w = mpf(0); dw = mpf(0)
        for i in range(NMAX):
            w += cs[i]*v[i]; dw += dcs[i]*v[i]
        if w <= 0: raise RuntimeError("w<=0")
        tot += S['W'][j]*(dw/w)*S['C'][j]*S['S2'][j]
    return (8/MPI)*tot

print("EST PEAK: small")
S320 = setup(320); S600 = setup(600)

print("=== b=1 sanity (must be 1) ===")
for beta in (1.0, 2.0):
    print("  beta=%.1f b=1 f'=%s" % (beta, mp.nstr(fpval(S320,beta,1),18)))

print("=== quadrature check f'(20), f'(14), b=2 ===")
for beta in (14.0, 20.0):
    print("  beta=%.0f : NQ320 %s ; NQ600 %s" % (beta, mp.nstr(fpval(S320,beta,2),18), mp.nstr(fpval(S600,beta,2),18)))

print("=== finite-difference check at beta=20, b=2 (h=0.1) ===")
h = 0.1
fd = (fval(S320,20+h,2)-fval(S320,20-h,2))/(2*h)
print("  f'(20) analytic = %s" % mp.nstr(fpval(S320,20.0,2),18))
print("  f'(20) from f  = %s" % mp.nstr(fd,18))

print("=== large beta: does f' come back down to pi(phi_b)? ===")
def limit_pi_phi(b):
    s = mpf(1)/mpf(b)**2
    return (16/MPI)*sin(MPI*s)/((1-s*s)*(9-s*s))
for b in (2,3,4):
    lim = limit_pi_phi(b)
    print("--- b=%d limit=%s ---" % (b, mp.nstr(lim,17)))
    for beta in (20.0, 25.0, 30.0, 40.0, 60.0):
        print("  beta=%5.1f f'=%s gap=%s" % (beta, mp.nstr(fpval(S320,beta,b),17), mp.nstr(lim-fpval(S320,beta,b),6)))
print("DONE")
