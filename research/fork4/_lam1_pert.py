import numpy as np, io, sys
from scipy.integrate import quad
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
print("EST PEAK: 0.05 GB")
print("="*78)
print("R213 (round 116): first-order perturbation of lambda_1(beta) -- verify lam1'(0)=0")
print("="*78)
print()
print("  claim: for f = D^{1/2}_{mn}, both |f|^2 and |grad f|^2 lie in 1/2 (x) 1/2 = 0 (+) 1,")
print("  which contains NO j=1/2 => <|f|^2 V> = <|grad f|^2 V> = 0 with V = 2 chi_{1/2}.")
print("  => lam1'(0) = 0.  (Both E' and Var' vanish at first order.)")
print()
print("  numerical check: lam1(beta) for small beta, fit lam1 = 3/4 + a beta^2")
def chips(t,j):
    if abs(np.sin(t/2))<1e-12: return 2*j+1.0
    return np.sin((j+0.5)*t)/np.sin(t/2)
JS=[0.0,0.5,1.0,1.5,2.0]
def lam1(beta):
    Z,_=quad(lambda t: np.sin(t/2)**2*np.exp(2*beta*np.cos(t/2)),0,2*np.pi,limit=600)
    w=lambda t: np.sin(t/2)**2*np.exp(2*beta*np.cos(t/2))/Z
    n=len(JS); G=np.zeros((n,n)); H=np.zeros((n,n)); h=1e-6
    def dchi(t,j): return (chips(t+h,j)-chips(t-h,j))/(2*h)
    for i,ji in enumerate(JS):
        for k,jk in enumerate(JS):
            G[i,k],_=quad(lambda t: w(t)*chips(t,ji)*chips(t,jk),0,2*np.pi,limit=800)
            H[i,k],_=quad(lambda t: w(t)*dchi(t,ji)*dchi(t,jk),0,2*np.pi,limit=800)
    G=0.5*(G+G.T); H=0.5*(H+H.T)
    ev,U=np.linalg.eigh(G); keep=ev>1e-12*ev.max()
    Gh=U[:,keep]@np.diag(1/np.sqrt(ev[keep]))@U[:,keep].T
    X=Gh@H@Gh; X=0.5*(X+X.T)
    ee=np.linalg.eigvalsh(X); nz=ee[ee>1e-9*ee.max()]
    return nz[0]
print("  %-10s %-18s %-16s"%("beta","lambda_1","(lam1-3/4)/beta^2"))
for beta in (0.02,0.05,0.1,0.2,0.4):
    l=lam1(beta)
    print("  %-10.3f %-18.10f %-16.8f"%(beta,l,(l-0.75)/beta**2))
print()
print("  => if the last column is roughly constant, lam1 = 3/4 + a beta^2 with a<0,")
print("     confirming lam1'(0)=0 and giving the second-order coefficient.")
print()
