# c2attack16_m6_exact.py -- M6 f'(beta) with chi_n computed in mpmath (Chebyshev recurrence)
# Removes the double-precision sin(n theta)/sin(theta) error near theta=0,pi.
import numpy as np
from mpmath import mp, mpf, cos, pi as MPI

mp.dps = 100
NMAX = 100
NQ = 320

_x, _w = np.polynomial.legendre.leggauss(NQ)
th_np = 0.5*np.pi*(_x+1.0)
wt_np = 0.5*np.pi*_w
c_np = np.cos(th_np); s2_np = np.sin(th_np)**2

# mp nodes and Chebyshev chi vectors (chi_1=1, chi_2=2c, chi_n=2c chi_{n-1}-chi_{n-2})
TH = [mpf(repr(float(t))) for t in th_np]
C = [mpf(repr(float(c))) for c in c_np]
CHI = []
for j in range(NQ):
    c = C[j]
    v = [mpf(1)]                      # n=1
    v.append(2*c)                     # n=2
    for n in range(3, NMAX+1):
        v.append(2*c*v[n-2] - v[n-3])
    CHI.append(v)
WT = [mpf(repr(float(w))) for w in wt_np]
COS = C
S2 = [mpf(repr(float(s))) for s in s2_np]

print("EST PEAK: small (mp lists)")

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
    tot = mpf(0); wmin = None
    for j in range(NQ):
        v = CHI[j]
        w = mpf(0); dw = mpf(0)
        for i in range(NMAX):
            w += cs[i]*v[i]; dw += dcs[i]*v[i]
        if wmin is None or w < wmin: wmin = w
        if w <= 0:
            raise RuntimeError("w<=0 at beta=%s j=%d w=%s" % (beta, j, mp.nstr(w,8)))
        tot += WT[j]*(dw/w)*COS[j]*S2[j]
    return (8/MPI)*tot, wmin

def limit_pi_phi(b):
    s = mpf(1)/mpf(b)**2
    return (16/MPI)*mp.sin(MPI*s)/((1-s*s)*(9-s*s))

print("=== M6 f' with mpmath chi (100 dps) ===")
for b in (2,3,4):
    lim = limit_pi_phi(b)
    print("--- b=%d limit=%s ---" % (b, mp.nstr(lim, 20)))
    prev = None
    for beta in (8.0, 10.0, 12.0, 14.0, 16.0, 18.0, 20.0):
        fp, wmin = m6_fp(beta, b)
        print("  beta=%5.1f f'=%s  gap=%s  w_min=%s%s" % (
            beta, mp.nstr(fp, 18), mp.nstr(lim-fp, 6), mp.nstr(wmin, 6),
            "" if prev is None else ("  d=%s" % mp.nstr(fp-prev, 6))))
        prev = fp
print("DONE")
