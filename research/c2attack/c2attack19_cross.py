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
TH=np.linspace(2e-4,np.pi-2e-4,1601)
def stats(beta):
    K=max(200,int(10*beta))
    A=np.array([m6(beta,4,t,K) for t in TH]); d=A-phi(TH)
    lo=TH<np.pi/2; hi=~lo
    return A.max(), d.max(), d[lo].min(), A, d
def bisect(f,lo,hi,it=30):
    for _ in range(it):
        mid=0.5*(lo+hi)
        if f(mid)>0: lo=mid
        else: hi=mid
    return 0.5*(lo+hi)
supA=lambda b: stats(b)[0]-1.291343
supD=lambda b: stats(b)[1]-0.671716
sand=lambda b: stats(b)[1]-stats(b)[2]
print("(b) crossing  supA=M*      beta = %.2f"%bisect(supA,10,40))
print("(a) crossing  supD=delta*  beta = %.2f"%bisect(supD,1,20))
print("sandwich violation onset   beta = %.2f"%bisect(sand,2.3,10))
print("sup|A'| at beta=2.3,10,20:")
for b in (2.3,10.0,20.0):
    A=stats(b)[3]; print("   beta=%.1f  sup|A'|=%.4f"%(b,np.max(np.abs(np.gradient(A,TH)))))
print("large-beta check A(pi) vs phi_4(pi)=1.171573:")
for b in (40.0,100.0):
    K=int(12*b); print("   beta=%.0f K=%d A(pi)=%.8f  phi=%.8f"%(b,K,m6(b,4,np.pi-1e-3,K),phi(np.pi)))
print("sandwich numbers at beta=10: sup_hi=%.6f inf_lo=%.6f gap=%.2e"%(stats(10.0)[1],stats(10.0)[2],stats(10.0)[1]-stats(10.0)[2]))
