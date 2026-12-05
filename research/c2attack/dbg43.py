import time
t0=time.time()
print("EST PEAK: 0.01 GB")
import numpy as np, mpmath as mp
from scipy.special import ive
mp.mp.dps = 55
beta = 10.0
m = 4
# double version
nmax = int(beta + 25*np.sqrt(beta) + 80)
c = ive(np.arange(nmax+2), beta)/ive(0, beta)
def RD_dp(th):
    co = np.cos(th)
    U = np.empty(nmax); U[0]=1.0
    if nmax>1: U[1]=2*co
    for k in range(2,nmax): U[k]=2*co*U[k-1]-U[k-2]
    n = np.arange(1,nmax+1,dtype=float)
    A = n*c[1:nmax+1]**m
    B = n*c[1:nmax+1]**(m-1)*0.5*(c[0:nmax]+c[2:nmax+2])
    D = np.sum(A*U); N = np.sum(B*U)
    return N/D
# mp version
I = [mp.besseli(n, beta) for n in range(nmax+3)]
Amp=[None]*(nmax+1); Bmp=[None]*(nmax+1)
for n in range(1,nmax+1):
    Amp[n]=n*I[n]**m; Bmp[n]=n*I[n]**(m-1)*((I[n-1]+I[n+1])/2)
def RD_mp(th):
    cc = mp.cos(th); U0=mp.mpf(1); U1=2*cc
    D=Amp[1]*U0; N=Bmp[1]*U0; Um2,Um1=U0,U1
    for n in range(2,nmax+1):
        U=2*cc*Um1-Um2; D+=Amp[n]*U; N+=Bmp[n]*U; Um2,Um1=Um1,U
    return N/D
for th in [0.001, 0.1, 1.0, 2.0, 3.0, 3.14]:
    a = RD_dp(th); b = RD_mp(mp.mpf(th))
    print("th=%6.3f  N/D dp=%.12f   mp=%.12f   diff=%.2e  psi_dp=%.8f psi_mp=%.8f"
          % (th, a, float(b), abs(a-float(b)), m*(1+1/beta)-m*a, float(m*(1+1/beta)-m*b)))
print("time %.1f"%(time.time()-t0))
