import time
t0 = time.time()
def guard():
    if time.time()-t0 > 200:
        print("TIME GUARD"); raise SystemExit(3)
print("EST PEAK: 0.25 GB")
import numpy as np
from scipy.special import ive
from scipy.fft import dct
import numpy.polynomial.chebyshev as CH
rng = np.random.default_rng(77113)

def rseq(beta, N):
    i0 = ive(0, beta)
    return np.array([ive(n, beta)/i0 for n in range(N+1)])

def coeffs(f, N):
    x = np.cos(np.pi*np.arange(N+1)/N)
    a = dct(f(x), type=1)/N
    a[0] *= 0.5; a[N] *= 0.5
    return a

def osc_quad(cG, beta, u):
    """osculating quadratic Q with T_b Q matching 2-jet of T_b G at u."""
    N = len(cG)-1
    r = rseq(beta, N)
    cH = cG*r
    H  = CH.chebval(u, cH)
    H1 = CH.chebval(u, CH.chebder(cH))
    H2 = CH.chebval(u, CH.chebder(CH.chebder(cH)))
    A, B, C = H, H1, H2/2.0
    if abs(r[2]) < 1e-300: return None
    q = C/r[2]; p = B/r[1]; s = A - q*(1-r[2])/2.0
    return s, p, q, (H, H1, H2)

def check(name, f, N=512, beta=2.3, npts=None, betas=None):
    if betas is None: betas=[beta]
    for b in betas:
        cG = coeffs(f, N)
        xg = np.cos(np.linspace(1e-4, np.pi-1e-4, npts or 801))
        worst = None; nbad=0; minq=None; minQ=None
        for u in xg:
            s,p,q,jj = osc_quad(cG, b, u)
            disc = p*p - 4*q*s
            # evaluate Q on [-1,1]
            Qv = s + p*xg + q*xg*xg
            mQ = Qv.min()
            bad = (disc < -1e-10*max(1.0,p*p+abs(4*q*s))) or (mQ <= 0)
            if bad: nbad += 1
            if minq is None or disc < minq: minq = disc
            if minQ is None or mQ < minQ: minQ = mQ
        print("  %-30s beta=%5.2f  minDisc=%+ .4e  min_u min Q=%+ .4e  #bad=%d/%d" % (name, b, minq, minQ, nbad, len(xg)))
        guard()

print("=== osculating quadratic test:  is it always real-rooted & positive? ===")
check("G=(1-u^2)^0.2", lambda x:(1-x*x)**0.2)
check("G=(1-u^2)^1", lambda x:(1-x*x))
check("G=(1-u^2)^2", lambda x:(1-x*x)**2)
check("G=(1+u)^2(1-u)^2", lambda x:(1+x)**2*(1-x)**2)
check("G=e^{-|u|}", lambda x:np.exp(-np.abs(x)))
check("G=e^{-u^2}", lambda x:np.exp(-x*x))
check("G=e^{u}", lambda x:np.exp(x))
check("G=1+0.5u", lambda x:1+0.5*x)
check("G=(1+0.5u)^2", lambda x:(1+0.5*x)**2)
check("G=(1+u)^0.3 (1-u)^0.7", lambda x:(1+x)**0.3*(1-x)**0.7)
check("G=(1-u^2)^0.2 e^{0.8u}", lambda x:(1-x*x)**0.2*np.exp(0.8*x))
check("G=e^{-6(u-0.2)^2}", lambda x:np.exp(-6*(x-0.2)**2))

print("\n=== same at several beta ===")
check("G=(1-u^2)^0.2", lambda x:(1-x*x)**0.2, betas=[0.1,1.0,2.3,10.0,50.0])
check("G=e^{-|u|}", lambda x:np.exp(-np.abs(x)), betas=[0.1,1.0,2.3,10.0,50.0])
check("G=(1-u^2)^2", lambda x:(1-x*x)**2, betas=[0.1,2.3,10.0])

print("\n=== real-rooted polynomial degrees 3..8 ===")
def make_rr(deg, rng):
    roots=[]
    for i in range(deg):
        sgn = 1 if rng.random()<0.5 else -1
        roots.append(sgn*(1.0+rng.exponential(1.0)))
    p = np.poly(roots)
    if np.polyval(p,0.0) < 0: p = -p
    p = p/np.polyval(p,0.0)
    return p
for deg in [3,4,5,6,8]:
    nb=0; tot=0; mind=1e9
    for tr in range(6):
        p = make_rr(deg, rng)
        f = lambda x, p=p: np.polyval(p,x)
        cG = coeffs(f, 64)
        xg = np.cos(np.linspace(1e-4,np.pi-1e-4,401))
        for u in xg:
            s,qq,q,jj = osc_quad(cG, 2.3, u)
            disc = qq*qq-4*q*s
            Qv = s+qq*xg+q*xg*xg
            tot+=1
            if disc < -1e-9*max(1,qq*qq+abs(4*q*s)) or Qv.min()<=0: nb+=1
            mind = min(mind, disc/max(1e-30,qq*qq+abs(4*q*s)))
    print("  deg=%d  #bad=%d/%d  min(relDisc)=%+ .3e"%(deg,nb,tot,mind))
    guard()

print("\n=== log-convex controls (should FAIL the osculating test) ===")
check("G=1+u^2 (log-convex)", lambda x:1+x*x, N=8)
check("G=1+1.2u^2", lambda x:1+1.2*x*x, N=8)

print("\nDONE %.1f s"%(time.time()-t0))
