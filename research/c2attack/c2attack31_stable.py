# -*- coding: utf-8 -*-
# C2ATTACK-31 part 8: numerically STABLE profile via log-domain convolution iteration
# (no cancellation); verifies L''<=0 and that max is attained at u->+1.
import time, numpy as np
t0=time.time()
EST_PEAK=2300*2300*8
print("EST PEAK: %.1f MB"%(EST_PEAK/1e6)); assert EST_PEAK<3e9
from scipy.special import ive

M=2048
th=2*np.pi*np.arange(M)/M
COSTH=np.cos(th)
COSD=np.cos(th[:,None]-th[None,:])       # circulant kernel
DTH=2*np.pi/M

def logrho(beta,m):
    f=(beta*COSD).copy() if False else beta*COSD[:,0].copy()   # log rho_1 = beta cos th
    for k in range(1,m):
        A=f[None,:]+beta*COSD
        mx=A.max(axis=1,keepdims=True)
        g=mx[:,0]+np.log(np.exp(A-mx).sum(axis=1))+np.log(DTH)
        f=g-g.max()
    return f

def Lpp_from_H(H):
    Hf=np.fft.rfft(H)
    k=np.arange(len(Hf))
    fac=1j*k
    H1=np.fft.irfft(Hf*fac, n=M)
    H2=np.fft.irfft(Hf*fac*fac, n=M)
    s=np.sin(th); c=np.cos(th)
    return (H2*s-H1*c)/s**3

def endpoint(beta,m,N=420):
    n=np.arange(N+1); cn=(ive(n,beta)/ive(0,beta))**m
    P=1+2*cn[1:].sum(); S2=(n[1:]**2*cn[1:]).sum(); S4=(n[1:]**4*cn[1:]).sum()
    P2=-2*S2; P4=2*S4
    return (P2+P4)/(3*P)-(P2/P)**2

print("="*100)
print("validation vs high-precision series values (beta<=10, m=4):")
print("="*100)
for beta,m in [(1,4),(2.3,9),(10,4),(10,16)]:
    H=logrho(beta,m); v=Lpp_from_H(H)
    j0=int(0.02*M); j1=M-j0
    print("  beta=%-5g m=%-3d  max over grid=%.6e   endpoint exact=%.6e   ratio=%.6f"
          %(beta,m,np.nanmax(v[j0:j1]),endpoint(beta,m),np.nanmax(v[j0:j1])/endpoint(beta,m)))

print()
print("="*100)
print("stable scan: beta grid x m=1..20 ; report max_u L'' (grid) vs endpoint exact")
print("="*100)
bgrid=[0.01,0.03,0.1,0.3,1.0,2.3,5.0,10.0,20.0,50.0,100.0]
print("  beta    m   max_grid          endpoint_exact     max<=0 ?  max==endpoint(u=1)?")
bad=[]
for beta in bgrid:
    for m in [1,2,3,4,5,6,8,10,12,16,20]:
        H=logrho(beta,m); v=Lpp_from_H(H)
        j0=int(0.03*M); j1=M-j0
        mx=np.nanmax(v[j0:j1]); ep=endpoint(beta,m)
        ok = (mx<=1e-9) and (ep<=0)
        if not ok: bad.append((beta,m,mx,ep))
        if abs(mx-ep)>1e-6*max(1e-12,abs(ep)) and mx>1e-12:
            tag="DIFF"
        else: tag=""
        print("  %-6g  %-3d  %+.6e   %+.6e    %s  %s"%(beta,m,mx,ep,"ok" if ok else "***", tag))
    if beta>=10: print("  " + "-"*80)
print()
print("violations:", bad if bad else "NONE")
print("DONE %.1fs"%(time.time()-t0))
