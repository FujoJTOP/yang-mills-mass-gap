# -*- coding: utf-8 -*-
# C2ATTACK-31 part 3: model tests
#  (a) heat-kernel (wrapped Gaussian) analogue: is log p_t(arccos u) concave in u?
#  (b) "mixed" products: P(θ)=sum_n c_n(b1)...c_n(bm) e^{inθ} -- is it cos-log-concave for unequal b's?
#  (c) zeros of P_m (Laguerre-Polya test) for m=2,3,4
import time, numpy as np
t0=time.time()
from scipy.special import ive
EST_PEAK=3000*3000*8
print("EST PEAK: %.1f MB"%(EST_PEAK/1e6)); assert EST_PEAK<3e9

def Lpp_from_coeffs(d, th):
    """d[0]=1, d[n]=2*chat_n; P=1+sum d_n cos(n th). returns (log P)'' in u."""
    N=len(d)-1; n=np.arange(1,N+1)
    C=np.cos(np.outer(th,n)); S=np.sin(np.outer(th,n))
    P=1.0+C@d[1:]
    D1=-(S*(n[None,:]*d[1:][None,:])).sum(1)
    D2=-(C*((n*n)[None,:]*d[1:][None,:])).sum(1)
    H1=D1/P; H2=D2/P-H1*H1
    s=np.sin(th); c=np.cos(th)
    return (H2*s-H1*c)/s**3

def scan(d, NG=4000):
    th=np.pi*(np.arange(NG)+0.5)/NG
    v=Lpp_from_coeffs(d,th)
    j=int(np.argmax(v)); return v[j], np.cos(th[j])

print("="*100); print("(a) wrapped Gaussian p_t(theta)=sum_n e^{-n^2 t/2} e^{in theta}: max_u (log p_t)''")
print("="*100)
for t in [0.01,0.1,0.5,1.0,2.0,5.0]:
    N=200 if t<1 else 40
    d=np.zeros(N+1); d[0]=1.0
    for n in range(1,N+1): d[n]=2*np.exp(-n*n*t/2)
    mx,u=scan(d)
    print("  t=%-6g  max=%+.6e  at u=%+.5f   %s"%(t,mx,u,"NEG" if mx<=0 else "*** POSITIVE ***"))

print(); print("="*100); print("(b) mixed products: coefficients c_n(b1)c_n(b2)... ; m up to 4")
print("="*100)
def cn(beta,N):
    n=np.arange(N+1); return ive(n,beta)/ive(0,beta)
cases=[(1,[10,0.5]),(1,[10,1]),(1,[50,0.1]),(1,[2.3,10,0.5]),(1,[10,10,0.5]),(1,[50,50,0.1]),(1,[10,10,10,0.5]),(1,[2.3,10,10,10])]
for beta,_ in cases[:0]: pass
for _,bs in cases:
    N=260
    p=np.ones(N+1)
    for b in bs: p=p*cn(b,N)
    d=np.empty(N+1); d[0]=1.0; d[1:]=2*p[1:]
    mx,u=scan(d,2000)
    print("  betas=%-24s max=%+.6e at u=%+.5f  %s"%(str(bs),mx,u,"NEG" if mx<=0 else "*** POSITIVE ***"))

print(); print("="*100); print("(c) zeros of P_m (monomial coefficients, numpy.roots): LP test")
print("="*100)
def poly_coeffs(beta,m,N):
    """monomial coeffs a_k of P(u)=1+2 sum_{n>=1} c_n^m T_n(u)"""
    b=np.array(cn(beta,N))**m
    d=np.empty(N+1); d[0]=1.0; d[1:]=2*b[1:]
    a=np.zeros(N+1)
    Tprev=np.zeros(N+1); Tprev[0]=1.0
    Tcur=np.zeros(N+1); Tcur[1]=1.0
    a+=d[0]*Tprev+d[1]*Tcur
    for n in range(2,N+1):
        Tnew=np.zeros(N+1)
        Tnew[1:]=2*Tcur[:-1]
        Tnew-=Tprev
        a+=d[n]*Tnew
        Tprev,Tcur=Tcur,Tnew
    return a
for beta,m,N in [(1,2,80),(1,3,80),(2.3,3,80),(1,4,70),(2.3,4,70),(1,3,120)]:
    a=poly_coeffs(beta,m,N)
    nz=np.nonzero(np.abs(a)>1e-300)[0]
    deg=int(nz[-1])
    aa=a[:deg+1]
    # scale for numerical stability: substitute u = R w  =>  coefficient a_k R^k
    R=max(1.0,np.max(np.abs(aa[1:]/np.maximum(np.abs(aa[:-1]),1e-300)))**0.5)
    aa2=aa*R**np.arange(deg+1)
    rt=np.roots(aa2[::-1])*R
    im=np.abs(rt.imag); re=rt.real
    rel=np.max(im/np.maximum(1.0,np.abs(re)))
    print("  beta=%-5g m=%d deg=%3d: #roots=%d  max|Im|/|Re|=%.3e  #|Im|>1e-6*|Re| = %d  min Re=%+.3f"
          %(beta,m,deg,len(rt),rel,int(np.sum(im>1e-6*np.maximum(1,np.abs(re)))),re.min()))
    idx=np.argsort(-im)[:4]
    for i in idx:
        print("       worst: Re=%+12.6f  Im=%+12.6e"%(re[i],rt.imag[i]))
print(); print("DONE %.1fs"%(time.time()-t0))
