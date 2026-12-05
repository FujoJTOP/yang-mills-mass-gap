import numpy as np
from scipy.special import ive
def chi_arr(theta,K):
    chi=np.zeros(K+2); c=np.cos(theta)
    if K>=1: chi[1]=1.0
    if K>=2: chi[2]=2.0*c
    for n in range(3,K+1): chi[n]=2.0*c*chi[n-1]-chi[n-2]
    return chi
def m6(beta,m,theta,K):
    n=np.arange(1,K+1,dtype=float); rho=np.zeros(K+3)
    rho[1:K+1]=n*ive(n,beta)/ive(1.0,beta)
    chi=chi_arr(theta,K+1); dimfac=n**(1.0-m)
    den=np.sum(rho[1:K+1]**m*dimfac*chi[1:K+1])
    fh=0.5*(rho[0:K]+rho[2:K+2])
    num=np.sum(fh*rho[1:K+1]**(m-1)*dimfac*chi[1:K+1])
    return m*(1.0-num/den)
def phi(t): return 4*(1-np.cos(t/4))
TH=np.linspace(1e-4,np.pi-1e-4,1201)
print("beta | inf_{<pi/2} delta (theta) | sup_{>pi/2} delta (theta) | sandwich ok? | A(0.01) | A(pi/2)")
for beta in (0.1,1.0,2.3,10.0,20.0,30.0):
    K=max(200,int(10*beta))
    A=np.array([m6(beta,4,t,K) for t in TH]); d=A-phi(TH)
    lo=TH<np.pi/2; hi=~lo
    i1=np.argmin(np.where(lo,d,1e9)); i2=np.argmax(np.where(hi,d,-1e9))
    print("%5.1f | %10.5f (th=%.3f) | %10.5f (th=%.3f) | %s | %8.5f | %8.5f"
          %(beta,d[i1],TH[i1],d[i2],TH[i2],"OK" if d[i2]<=d[i1] else "NO", A[0], m6(beta,4,np.pi/2,K)))
