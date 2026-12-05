# c2attack16_m6_hp.py -- M6 model f'(beta) at high precision for beta in [8,20]
# Uses Miller downward recurrence for I_n(beta) ratios (stable), so the character series
# can be summed at 60 digits and the cancellation at large beta is harmless.
import numpy as np
from mpmath import mp, mpf, exp, sin, cos, pi as MPI

mp.dps = 60

NQ = 400
_x, _w = np.polynomial.legendre.leggauss(NQ)
th_np = 0.5*np.pi*(_x+1.0)
wt_np = 0.5*np.pi*_w
sinth_np = np.sin(th_np); costh_np = np.cos(th_np)
NMAX = 90
nvec = np.arange(1, NMAX+2, dtype=float)
P = np.sin(np.outer(nvec, th_np))/sinth_np     # chi_n(theta), double (1e-16)
wt = [mpf(repr(float(w))) for w in wt_np]
costh = [mpf(repr(float(c))) for c in costh_np]
sin2 = [mpf(repr(float(s*s))) for s in sinth_np]
th = [mpf(repr(float(t))) for t in th_np]

print("EST PEAK: negligible (lists only)")

def ive_ratios(beta, N, M=None):
    """return g[n]=I_n(beta)e^{-beta} / (I_1(beta)e^{-beta}) for n=0..N+2, Miller recurrence."""
    beta = mpf(repr(float(beta)))
    if M is None:
        M = N + 100
    f = [mpf(0)]*(M+3)
    f[M] = mpf(1)      # f[M+1] = 0
    for n in range(M, 0, -1):
        f[n-1] = f[n+1] + (2*n/beta)*f[n]
    f1 = f[1]
    return [f[n]/f1 for n in range(0, N+3)]

def m6_fp(beta_np, b):
    g = ive_ratios(beta_np, NMAX)
    gp = [mpf(0)]*(NMAX+3)   # ive'(n)/ive(1)
    for n in range(0, NMAX+2):
        lo = g[n-1] if n >= 1 else mpf(0)
        hi = g[n+1]
        gp[n] = (lo+hi)/2 - g[n]
    base = g[1]           # = 1
    dbase = gp[1]
    cs = []; dcs = []
    for n in range(1, NMAX+1):
        rho = n*g[n]
        drho = n*(gp[n] - g[n]*dbase)      # d/dbeta [ive(n)/ive(1)] ; base ratio form
        c = rho**(b*b) * mpf(n)**(1-b*b)
        dc = mpf(b*b) * rho**(b*b-1) * drho * mpf(n)**(1-b*b)
        cs.append(c); dcs.append(dc)
    tot = mpf(0)
    for j in range(NQ):
        w = mpf(0); dw = mpf(0)
        for i in range(NMAX):
            ch = P[i, j]
            w += cs[i]*ch
            dw += dcs[i]*ch
        if w <= 0:
            raise RuntimeError("w<=0 at beta=%s j=%d w=%s" % (beta_np, j, w))
        tot += wt[j]*(dw/w)*costh[j]*sin2[j]
    return (8/MPI)*tot

def limit_pi_phi(b):
    s = mpf(1)/mpf(b)**2
    return (16/MPI)*sin(MPI*s)/((1-s*s)*(9-s*s))

print("=== M6 f' at high precision (Miller recurrence, 60 dps) ===")
for b in (2,3,4):
    lim = limit_pi_phi(b)
    print("--- b=%d : limit pi(phi_b)=%s ; I_limit=(3pi/8)*=%s ---" % (b, mp.nstr(lim, 20), mp.nstr((3*MPI/8)*lim, 20)))
    prev = None
    for beta in (8.0, 10.0, 12.0, 14.0, 16.0, 18.0, 20.0):
        fp = m6_fp(beta, b)
        I = (3*MPI/8)*fp
        d = "" if prev is None else ("   d(fp)=%s" % mp.nstr(fp-prev, 6))
        print("  beta=%5.1f  f'=%s  I=%s  gap=%s%s" % (beta, mp.nstr(fp, 18), mp.nstr(I, 18), mp.nstr(lim-fp, 6), d))
        prev = fp
    print("   f''(fd, h=1e-3) at beta=10,14,18:")
    for beta in (10.0, 14.0, 18.0):
        h = 1e-3
        d2 = (m6_fp(beta+h,b) - 2*m6_fp(beta,b) + m6_fp(beta-h,b))/(h*h)
        print("     beta=%.1f  f''=%s" % (beta, mp.nstr(d2, 6)))

print("\n=== cross-check vs double precision ===")
for b in (2,3):
    for beta in (4.0, 6.0):
        print("  b=%d beta=%.1f  hp f'=%s" % (b, beta, mp.nstr(m6_fp(beta,b), 18)))
print("\nDONE")
