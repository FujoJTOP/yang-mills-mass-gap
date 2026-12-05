import time
t0=time.time()
def guard():
    if time.time()-t0>150: print("TIME GUARD"); raise SystemExit(3)
print("EST PEAK: 0.05 GB")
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

print("=== A. second variation, numeric check at G=1 (scaled perturbation) ===")
beta=2.3; N=32; r=rseq(beta,N)
th=np.array([np.arccos(0.0),np.arccos(0.3)])
for nm,targ in [("T_b^{-1}(1-u^2)",lambda x:1-x*x),("T_b^{-1}(u)",lambda x:x)]:
    cH = coeffs(targ,N)/r
    s = 1.0/np.max(np.abs(targ(np.cos(np.linspace(0,np.pi,2001)))))
    cH = cH*s
    eps=2e-3
    c0=np.zeros(N+1); c0[0]=1.0
    phi=lambda c: crit(c,beta,th)
    num=(phi(c0+eps*cH)-2*phi(c0)+phi(c0-eps*cH))/eps**2
    # analytic: -d_u^2 [(T_b H)^2]/1
    uu=np.cos(np.pi*np.arange(N+1)/N); QQ=(CH.chebval(uu,cH*r))**2
    cQ=dct(QQ,type=1)/N; cQ[0]*=0.5; cQ[N]*=0.5
    ana=-CH.chebval(np.cos(th),CH.chebder(CH.chebder(cQ)))
    print("  H=%s : numeric=%s  analytic=%s"%(nm,np.round(num,6),np.round(ana,6)))

print("\n=== B. log-linear family: T_b(e^{ku}) closed form, criterion identity, Turan ===")
def Hdir(G,u,beta,nq=400):
    xq,wq=np.polynomial.legendre.leggauss(nq); psi=(xq+1)*np.pi/2; w=wq*np.pi/2
    t=np.arccos(u)
    integ=np.exp(beta*np.cos(t)*np.cos(psi))*np.cosh(beta*np.sin(t)*np.sin(psi))*G(np.cos(psi))
    return np.sum(w*integ)/(np.pi*ive(0,beta)*np.exp(beta))
for beta in [0.3,2.3,10.0]:
    for kap in [0.4,2.5,-3.0]:
        worst=0.0; worstd=0.0
        for u in [-0.9,-0.4,0.0,0.55,0.95]:
            y=np.sqrt(beta*beta+kap*kap+2*beta*kap*u)
            closed=ive(0,y)/ive(0,beta)     # I0(y)/I0(beta) = ive0(y)e^y/(ive0(b)e^b)
            closed=ive(0,y)*np.exp(y)/(ive(0,beta)*np.exp(beta))
            d=Hdir(lambda x: np.exp(kap*x),u,beta)
            worst=max(worst,abs(closed-d)/d)
            # criterion identity
            rr=ive(1,y)/ive(0,y); r2=ive(2,y)/ive(0,y)
            lhs=beta*beta*kap*kap/(y*y)*(1-rr*rr-2*rr/y)
            rhs=beta*beta*kap*kap/(y*y)*(r2-rr*rr)
            worstd=max(worstd,abs(lhs-rhs))
        print("  beta=%5.2f k=%+ .1f :  relerr closed-vs-kernel=%.2e ; |ident(1-r^2-2r/y)-(r2-r^2)|=%.2e ; max_u crit=%+ .3e"%(
            beta,kap,worst,worstd, max([crit(coeffs(lambda x,k=kap:np.exp(k*x),64),beta,np.linspace(1e-3,np.pi-1e-3,2000)).max()])))
        guard()
print("\n  Turan r_1^2 >= r_2 checks:")
for y in [0.05,0.5,1,3,10,50,300]:
    r1=ive(1,y)/ive(0,y); r2=ive(2,y)/ive(0,y)
    print("    y=%7.2f r1^2-r2=%+ .3e"%(y,r1*r1-r2))
print("\nDONE %.1f s"%(time.time()-t0))

