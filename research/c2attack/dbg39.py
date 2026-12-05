import numpy as np
from scipy.special import ive
from scipy.fft import dct
import numpy.polynomial.chebyshev as CH

N=8; beta=2.3
j=np.arange(N+1); x=np.cos(np.pi*j/N)
f=lambda x:(1+0.5*x)**2
fx=f(x)
a=dct(fx,type=1)/N
print("a =",a)
print("check T1: f=x ->", dct(x,type=1)/N)
print("check T2: f=2x^2-1 ->", dct(2*x*x-1,type=1)/N)
i0=ive(0,beta); r=np.array([ive(n,beta)/i0 for n in range(N+1)])
print("r =",r)
cH=a*r
u=0.0
H=CH.chebval(u,cH)
print("spectral H(0) =",H)
# hand: A = s+q/2(1-r2), etc
s,p,q=1.0,1.0,0.25
A=s+q/2*(1-r[2]); B=p*r[1]; C=q*r[2]
print("A,B,C=",A,B,C,"A=",A)
# direct kernel
xq,wq=np.polynomial.legendre.leggauss(300)
psi=(xq+1)*np.pi/2; w=wq*np.pi/2
th=np.arccos(u)
integ=np.exp(beta*np.cos(th)*np.cos(psi))*np.cosh(beta*np.sin(th)*np.sin(psi))*f(np.cos(psi))
Hd=np.sum(w*integ)/(np.pi*i0*np.exp(beta))
print("direct H(0) =",Hd)
# full H for several u
for uu in [-0.6,0.0,0.7]:
    integ=np.exp(beta*np.cos(np.arccos(uu))*np.cos(psi))*np.cosh(beta*np.sin(np.arccos(uu))*np.sin(psi))*f(np.cos(psi))
    Hd=np.sum(w*integ)/(np.pi*i0*np.exp(beta))
    Hs=CH.chebval(uu,cH)
    print("u=%.2f direct=%.10f spectral=%.10f"%(uu,Hd,Hs))
