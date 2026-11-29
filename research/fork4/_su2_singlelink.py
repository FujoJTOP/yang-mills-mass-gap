import numpy as np, io, sys, time
from scipy.integrate import quad
t0=time.time()
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
print("EST PEAK: 0.2 GB")
print("="*78)
print("R210 (round 113): SU(2) single-link conditional Poincare constant c(beta)")
print("="*78)
print()
print("  aligned worst case: pi(dU) ~ exp(2 beta cos(theta/2)) dU  (class function)")
print("  class-function reduction: basis chi_j, j=0,1/2,1,3/2,2 ; metric |grad f|^2 = 2 (df/dtheta)^2")
print()
def chips(t,j):
    if abs(np.sin(t/2))<1e-12: return 2*j+1.0
    return np.sin((j+0.5)*t)/np.sin(t/2)
# Haar-normalised class measure: dmu = Z^{-1} sin^2(t/2) dt  (t in [0,2pi])
def const(beta):
    f=lambda t: np.sin(t/2)**2*np.exp(2*beta*np.cos(t/2))
    v,_=quad(f,0,2*np.pi,limit=600); return v
JS=[0.0,0.5,1.0,1.5,2.0]
def matrices(beta):
    Z=const(beta)
    w=lambda t: np.sin(t/2)**2*np.exp(2*beta*np.cos(t/2))/Z
    n=len(JS)
    G=np.zeros((n,n)); H=np.zeros((n,n))
    for i,ji in enumerate(JS):
        for k,jk in enumerate(JS):
            f=lambda t: w(t)*chips(t,ji)*chips(t,jk)
            G[i,k],_=quad(f,0,2*np.pi,limit=800)
            # d/dt chi_j  ;  E = int w * 2 * chi_i' chi_k'
            def dchi(t,j):
                h=1e-6
                return (chips(t+h,j)-chips(t-h,j))/(2*h)
            f2=lambda t: w(t)*2.0*dchi(t,ji)*dchi(t,jk)
            H[i,k],_=quad(f2,0,2*np.pi,limit=800)
    return G,H
def CP(beta):
    G,H=matrices(beta)
    G=0.5*(G+G.T); H=0.5*(H+H.T)
    ev,U=np.linalg.eigh(G)
    keep=ev>1e-12*ev.max()
    Gh=U[:,keep]@np.diag(1/np.sqrt(ev[keep]))@U[:,keep].T
    X=Gh@H@Gh; X=0.5*(X+X.T)
    ee=np.linalg.eigvalsh(X)
    nz=ee[ee>1e-9*ee.max()]
    return 1.0/nz[0], ee
print("  %-10s %-20s"%("beta","c = 1/lambda_min"))
for beta in (0.0,0.05,0.1,0.2,0.5,1.0,2.0,5.0):
    c,ee=CP(beta)
    print("  %-10.3f %-20.10f"%(beta,c))
print()
print("  check: beta=0 must give 4/3 = 1.3333333333")
print("  max over the scan tells whether c stays <= 4/3")
mx=0.0
for beta in np.linspace(0,3,31):
    c,_=CP(beta); mx=max(mx,c)
print("  max_{beta in [0,3]} c = %.10f"%mx)
print("  4/3 = %.10f"%(4/3))
print()
print("  elapsed %.1fs"%(time.time()-t0))
