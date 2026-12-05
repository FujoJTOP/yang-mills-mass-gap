# -*- coding: utf-8 -*-
# C2ATTACK-31 part 9: stable scan (fixed: exclude windows around theta=0, pi, 2pi)
import time, numpy as np
t0=time.time()
EST_PEAK=2100*2100*8
print("EST PEAK: %.1f MB"%(EST_PEAK/1e6)); assert EST_PEAK<3e9
from scipy.special import ive
M=2048
th=2*np.pi*np.arange(M)/M
COSD=np.cos(th[:,None]-th[None,:])
DTH=2*np.pi/M
def logrho(beta,m):
    f=beta*COSD[:,0].copy()
    for k in range(1,m):
        A=f[None,:]+beta*COSD
        mx=A.max(axis=1,keepdims=True)
        g=mx[:,0]+np.log(np.exp(A-mx).sum(axis=1))+np.log(DTH)
        f=g-g.max()
    return f
def Lpp_from_H(H):
    Hf=np.fft.rfft(H); k=np.arange(len(Hf)); fac=1j*k
    H1=np.fft.irfft(Hf*fac,n=M); H2=np.fft.irfft(Hf*fac*fac,n=M)
    s=np.sin(th); c=np.cos(th)
    return (H2*s-H1*c)/s**3
def endpoint(beta,m,N=420):
    n=np.arange(N+1); cn=(ive(n,beta)/ive(0,beta))**m
    P=1+2*cn[1:].sum(); S2=(n[1:]**2*cn[1:]).sum(); S4=(n[1:]**4*cn[1:]).sum()
    P2=-2*S2; P4=2*S4
    return (P2+P4)/(3*P)-(P2/P)**2
w=int(0.06*M)
keep=np.ones(M,bool)
for c0 in [0.0,M/2]:
    idx=np.arange(M)
    d=np.minimum(np.abs(idx-c0),M-np.abs(idx-c0))
    keep &= (d> w)
print("="*100)
print("stable scan (window |theta - k*pi| > 0.06); columns: max over window, exact endpoint, verdict")
print("="*100)
print("  beta    m    max_window        endpoint(u=1)     verdict")
bad=[]
for beta in [0.1,0.3,1.0,2.3,5.0,10.0,20.0,50.0,100.0]:
    for m in [1,2,3,4,5,6,8,10,12,16,20]:
        H=logrho(beta,m); v=Lpp_from_H(H)
        vv=v[keep]; vv=vv[np.isfinite(vv)]
        mx=float(np.max(vv)); ep=endpoint(beta,m)
        ok = mx<=1e-7 or m==1
        if not ok: bad.append((beta,m,mx))
        print("  %-6g  %-3d  %+.6e     %+.6e      %s"%(beta,m,mx,ep,"ok" if ok else "*** POS"))
    print("  "+"-"*70)
print("violations (mx>1e-7, m>=2):", bad if bad else "NONE")
print()
print("check that the max is attained near u=+1 : argmax theta/pi")
for beta in [1.0,10.0,50.0]:
    for m in [2,4,16]:
        H=logrho(beta,m); v=Lpp_from_H(H); vv=np.where(keep,v,-np.inf)
        j=int(np.nanargmax(vv))
        print("   beta=%-5g m=%-3d  argmax theta = %.4f pi   max=%+.6e  endpoint=%+.6e"
              %(beta,m,th[j]/np.pi,np.nanmax(vv),endpoint(beta,m)))
print("DONE %.1fs"%(time.time()-t0))
