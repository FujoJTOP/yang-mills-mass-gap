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
    return m*(1.0-num/den), den, num
def quad2(beta,theta,NA=400,NP=400):
    xa,wa=np.polynomial.legendre.leggauss(NA); xp,wp=np.polynomial.legendre.leggauss(NP)
    a=0.5*np.pi*(xa+1); wa2=0.5*np.pi*wa; p=0.5*np.pi*(xp+1); wp2=0.5*np.pi*wp
    aa=a[:,None]; pp=p[None,:]
    q2=np.cos(aa)*np.cos(theta)+np.sin(aa)*np.sin(theta)*np.cos(pp)
    act=(1-np.cos(aa))+(1-q2); w=np.outer(wa2,wp2)*(np.sin(aa)**2)*np.sin(pp)
    return np.sum(w*act*np.exp(-beta*act))/np.sum(w*np.exp(-beta*act))
print("m=2 formula vs quadrature, large beta:")
for beta in (10.0,20.0,30.0,40.0):
    for th in (0.3,1.5,2.8,np.pi-1e-3):
        K=max(200,int(10*beta))
        f=m6(beta,2,th,K)[0]; q=quad2(beta,th)
        print("  beta=%4.0f th=%.4f  formula=%12.6f  quad=%12.6f  diff=%+.2e"%(beta,th,f,q,f-q))
print("m=4 K-scan at large beta:")
for beta in (30.0,40.0):
    for K in (60,120,240,480,960):
        v=m6(beta,4,np.pi-1e-3,K)
        print("  beta=%4.0f K=%4d  A=%14.6f  den=%.3e num=%.3e"%(beta,K,v[0],v[1],v[2]))
