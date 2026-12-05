import numpy as np
from scipy.special import ive
from mpmath import mp, mpf, besseli, sin, cos, pi as MPI
mp.dps=50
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
TH=np.linspace(2e-4,np.pi-2e-4,2401)
def sand(b):
    A=np.array([m6(b,4,t,max(200,int(12*b))) for t in TH]); d=A-phi(TH)
    lo=TH<np.pi/2
    return d[~lo].max()-d[lo].min()
def supD(b):
    A=np.array([m6(b,4,t,max(200,int(12*b))) for t in TH]); return (A-phi(TH)).max()
print("sandwich onset beta_sand = %.3f"%np.interp(0,sorted([sand(b) for b in np.linspace(2.3,4.6,12)]),np.linspace(2.3,4.6,12)))
for b in (2.3,2.6,3.0,3.4,3.8,4.2,10.0):
    print("  beta=%.1f  sup_hi-inf_lo=%+.3e"%(b,sand(b)))
print("(a) crossing: supD(beta)=0.671716 at beta=%.3f"%np.interp(0.671716,sorted([supD(b) for b in np.linspace(13,3,15)]),np.linspace(13,3,15)))
def m6_mp(beta,m,theta,K):
    beta=mpf(beta); th=mpf(theta); I1=besseli(1,beta)
    rho=[mpf(0)]*(K+3)
    for n in range(1,K+1): rho[n]=mpf(n)*besseli(n,beta)/I1
    c=cos(th); chi=[mpf(0)]*(K+2); chi[1]=mpf(1)
    if K>=2: chi[2]=2*c
    for n in range(3,K+1): chi[n]=2*c*chi[n-1]-chi[n-2]
    den=mpf(0); num=mpf(0)
    for n in range(1,K+1):
        f=mpf(n)**(1-m); den+=rho[n]**m*f*chi[n]; num+=mpf(1)/2*(rho[n-1]+rho[n+1])*rho[n]**(m-1)*f*chi[n]
    return m*(1-num/den)
print("(b) crossing with mpmath: sup over 12 theta points of A:")
ths=[1.5708,1.8,2.0,2.2,2.37,2.5,2.7,2.85,2.95,3.05,3.12,3.1406]
for beta in (26.0,27.0,28.0,29.0,30.0):
    K=int(12*np.sqrt(beta))+70
    v=[float(m6_mp(beta,4,t,K)) for t in ths]
    print("  beta=%4.1f supA=%.6f at th=%.3f  A(pi)=%.6f"%(beta,max(v),ths[int(np.argmax(v))],v[-1]))
print("constants: env(pi/2)=%.6f env(pi)=%.6f  ratios to M*=%.4f, %.4f"%(4*(1+np.cos(np.pi/8)),4*(1+np.cos(np.pi/4)),4*(1+np.cos(np.pi/8))/1.291343,4*(1+np.cos(np.pi/4))/1.291343))
print("delta envelopes: 8cos(pi/8)=%.6f 8cos(pi/4)=%.6f ratios to 0.671716: %.3f, %.3f"%(8*np.cos(np.pi/8),8*np.cos(np.pi/4),8*np.cos(np.pi/8)/0.671716,8*np.cos(np.pi/4)/0.671716))
