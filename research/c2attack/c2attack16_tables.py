# c2attack16_tables.py -- final tables for C2ATTACK-16:
#  (A) 2D Wilson-closed model: f', I=(3pi/8) f', sign of dI/dbeta, maxima, limit
#  (B) M6 model: same, with mpmath exact chi and Miller ratios (100 dps)
import numpy as np
from scipy.special import ive
from scipy.optimize import brentq, minimize_scalar
from mpmath import mp, mpf, sin, cos, log, pi as MPI

THREE_PI_8 = 3.0*np.pi/8.0
print("EST PEAK: small")

# ---------------- (A) 2D ----------------
def c1h(x): return ive(2.0, x)/ive(1.0, x)
def c1h_d(x):
    c = c1h(x); return 1.0 - c*c - 3.0*c/x
def c1h_dd(x):
    c = c1h(x); cp = c1h_d(x); return -2.0*c*cp - 3.0*cp/x + 3.0*c/x**2
def beta_prime(beta, b):
    lt = b*b*np.log(c1h(beta))
    g = lambda u: np.log(c1h(np.exp(u))) - lt
    return np.exp(brentq(g, -250.0, 5.0, xtol=1e-14, rtol=1e-15, maxiter=300))
def fp1(beta, b):
    c = c1h(beta); cp = c1h_d(beta)
    return b*b*c**(b*b-1)*cp/c1h_d(beta_prime(beta,b))
def fpp1(beta, b):
    c = c1h(beta); cp = c1h_d(beta); cpp = c1h_dd(beta)
    fpp = fp1(beta,b)
    A = b*b*c**(b*b-2)*((b*b-1)*cp*cp + c*cpp)
    return (A - fpp*fpp*c1h_dd(beta_prime(beta,b)))/c1h_d(beta_prime(beta,b))

print("\n=== (A) 2D Wilson-closed (Migdal) ===")
print(" b  beta      f'=dI/dbeta/(3pi/8)      I=(3pi/8)f'      sign dI/dbeta")
for b in (2,3,4):
    for beta in (0.5, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 12.0, 16.0, 20.0):
        fp = fp1(beta,b); sc = '+' if fpp1(beta,b) > 0 else '-'
        print(" %d  %6.3f   %16.10f   %16.10f    %s" % (b, beta, fp, THREE_PI_8*fp, sc))
    r = minimize_scalar(lambda x: -fp1(x,b), bounds=(0.05,40.0), method='bounded', options={'xatol':1e-13})
    print("   MAX: f'=%.12f at beta=%.10f ; I_max=%.12f ; limit f'=%.10f ; limit I=%.10f" %
          (fp1(r.x,b), r.x, THREE_PI_8*fp1(r.x,b), 1.0/b**2, THREE_PI_8/b**2))
print("   free field (b>=2): f'=1, I=3pi/8=%.12f (equality)" % THREE_PI_8)

# ---------------- (B) M6 ----------------
mp.dps = 100
NMAX = 100
NQ = 320
_x, _w = np.polynomial.legendre.leggauss(NQ)
th_np = 0.5*np.pi*(_x+1.0); wt_np = 0.5*np.pi*_w
C = [mpf(repr(float(v))) for v in np.cos(th_np)]
S2 = [mpf(repr(float(v))) for v in np.sin(th_np)**2]
W = [mpf(repr(float(v))) for v in wt_np]
CHI = []
for j in range(NQ):
    c = C[j]; v = [mpf(1), 2*c]
    for n in range(3, NMAX+1): v.append(2*c*v[n-2]-v[n-3])
    CHI.append(v)
def ive_ratios(beta, N, M=None):
    beta = mpf(repr(float(beta)))
    if M is None: M = N + 140
    f = [mpf(0)]*(M+3); f[M] = mpf(1)
    for n in range(M, 0, -1): f[n-1] = f[n+1] + (2*n/beta)*f[n]
    return [f[n]/f[1] for n in range(0, N+3)]
def m6_fp(beta, b):
    g = ive_ratios(beta, NMAX)
    gp = [mpf(0)]*(NMAX+3)
    for n in range(0, NMAX+2):
        lo = g[n-1] if n >= 1 else mpf(0); gp[n] = (lo+g[n+1])/2 - g[n]
    cs=[]; dcs=[]
    for n in range(1, NMAX+1):
        rho = n*g[n]; drho = n*(gp[n]-g[n]*gp[1])
        cs.append(rho**(b*b)*mpf(n)**(1-b*b))
        dcs.append(mpf(b*b)*rho**(b*b-1)*drho*mpf(n)**(1-b*b))
    tot = mpf(0)
    for j in range(NQ):
        v = CHI[j]; w = mpf(0); dw = mpf(0)
        for i in range(NMAX): w += cs[i]*v[i]; dw += dcs[i]*v[i]
        if w <= 0: raise RuntimeError("w<=0")
        tot += W[j]*(dw/w)*C[j]*S2[j]
    return (8/MPI)*tot
def limit_pi_phi(b):
    s = mpf(1)/mpf(b)**2
    return (16/MPI)*sin(MPI*s)/((1-s*s)*(9-s*s))

print("\n=== (B) M6 (plaquette-factorized) ===")
print(" b  beta      f'=I/(3pi/8)              I=(3pi/8)f'        sign dI/dbeta")
for b in (2,3,4):
    for beta in (1.0, 2.0, 4.0, 6.0, 8.0, 10.0, 12.0, 14.0, 16.0, 18.0, 20.0):
        fp = m6_fp(beta,b)
        h = 0.05
        d = (m6_fp(beta+h,b)-m6_fp(beta-h,b))/(2*h)    # f''
        sc = '+' if d > 0 else '-'
        print(" %d  %6.2f   %22s   %22s    %s" % (b, beta, mp.nstr(fp,14), mp.nstr((3*MPI/8)*fp,14), sc))
    lim = limit_pi_phi(b)
    print("   limit pi(phi_b)=%s ; I_limit=%s" % (mp.nstr(lim,16), mp.nstr((3*MPI/8)*lim,16)))
print("\n   b=2 near the global maximum (beta > 20):")
for beta in (20.0, 21.0, 22.0, 23.0, 24.0, 25.0):
    print("     beta=%.1f f'=%s" % (beta, mp.nstr(m6_fp(beta,2),16)))
print("DONE")
