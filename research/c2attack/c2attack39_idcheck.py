import numpy as np
from scipy.special import ive
from scipy.fft import dct
import numpy.polynomial.chebyshev as CH
def rseq(beta,N):
    i0=ive(0,beta); return np.array([ive(n,beta)/i0 for n in range(N+1)])
def coeffs(f,N):
    x=np.cos(np.pi*np.arange(N+1)/N); a=dct(f(x),type=1)/N
    a[0]*=0.5; a[N]*=0.5; return a
def crit(cG,beta,th):
    N=len(cG)-1; cH=cG*rseq(beta,N); u=np.cos(th)
    H=CH.chebval(u,cH); c1=CH.chebder(cH); c2=CH.chebder(c1)
    H1=CH.chebval(u,c1); H2=CH.chebval(u,c2)
    return (H2*H-H1*H1)/(H*H)
# identity check: (logH)''(u) = E_nu[a] + Var_nu(s)  via Gauss-Legendre in psi
def identity(G,beta,u,nq=1200):
    xq,wq=np.polynomial.legendre.leggauss(nq); psi=(xq+1)*np.pi/2; w=wq*np.pi/2
    th=np.arccos(u); uu=u; W=np.cos(psi); b=np.sin(psi); a=np.sin(th)
    Lam=(2.0/(2*np.pi*ive(0,beta)*np.exp(beta)))*np.exp(beta*uu*W)*np.cosh(beta*a*b)
    s=beta*(W-(uu*b/a)*np.tanh(beta*a*b))
    aa=(beta**2*b**2*uu**2/a**2)/np.cosh(beta*a*b)**2 - beta*b*np.tanh(beta*a*b)/a**3
    Gw=G(W); Z=np.sum(w*Gw*Lam)
    Enu_a=np.sum(w*Gw*Lam*aa)/Z
    Enu_s=np.sum(w*Gw*Lam*s)/Z
    Enu_s2=np.sum(w*Gw*Lam*s*s)/Z
    return Enu_a+Enu_s2-Enu_s**2
for (nm,G,N) in [("(1+0.5u)^2",lambda x:(1+0.5*x)**2,8),("(1-u^2)^2",lambda x:(1-x*x)**2,64),("e^{-2|u|}",lambda x:np.exp(-2*np.abs(x)),512)]:
    for beta in [0.7,2.3,10.0]:
        for u in [-0.6,0.0,0.65]:
            val=identity(G,beta,u)
            val2=crit(coeffs(G,N),beta,np.array([np.arccos(u)]))[0]
            print("%-12s beta=%5.2f u=%+.2f  E_nu[a]+Var=%+ .8e   spectral=%+ .8e   rel=%.1e"%(nm,beta,u,val,val2,abs(val-val2)/max(1e-12,abs(val2))))

