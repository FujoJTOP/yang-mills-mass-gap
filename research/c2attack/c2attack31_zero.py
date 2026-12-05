# -*- coding: utf-8 -*-
# C2ATTACK-31 part 2: (a) beta=50 rows at very high precision (series cancellation e^{-2 beta m})
# (b) zeros of P_m (Laguerre-Polya test): are all zeros real negative ?
# (c) is u -> (log P_m)'' monotone increasing ?
import time, sys
t0=time.time()
def guard(lim=230.0):
    if time.time()-t0>lim:
        print("TIME GUARD abort %.0fs"%(time.time()-t0)); raise SystemExit(3)
import numpy as np
EST_PEAK=200*200*8+400*400*16
print("EST PEAK: %.3f MB"%(EST_PEAK/1e6)); assert EST_PEAK<3e9
import mpmath as mp

# ---------- (a) beta=50, high precision ----------
mp.mp.dps=160
print("="*100); print("(a) beta=50 : high-precision (dps=160) profile of (log P_m)''")
print("="*100)
beta=mp.mpf(50)
N=170
i0=mp.besseli(0,beta)
cs=[]
for n in range(N+1):
    cs.append(mp.besseli(n,beta)/i0)
    guard()
print("  coefficients ready  (c_1=%.6f, c_50=%.3e, c_170=%.3e)"%(float(cs[1]),float(cs[50]),float(cs[170])))
def Lpp_mp(m,theta):
    P=mp.mpf(1);D1=mp.mpf(0);D2=mp.mpf(0)
    for n in range(1,N+1):
        cn=cs[n]**m
        P+=2*cn*mp.cos(n*theta); D1-=2*cn*n*mp.sin(n*theta); D2-=2*cn*n*n*mp.cos(n*theta)
    H1=D1/P; H2=D2/P-H1*H1
    s=mp.sin(theta); c=mp.cos(theta)
    return (H2*s-H1*c)/s**3
for m in [1,2,3,4,9,16]:
    # theta grid: dense near 0 and pi
    ths=[mp.pi*mp.mpf(j)/60 for j in range(1,60)]
    best=-mp.inf; bth=None
    for th in ths:
        v=Lpp_mp(m,th)
        if v>best: best,bth=v,th
    v0=Lpp_mp(m,mp.mpf('1e-25'))
    print("  m=%-3d  max over grid=%+.10e at theta=%.4f  |  L''(u->+1)=%+.10e"%(m,float(best),float(bth),float(v0)))
    guard()
print()
print("  (u->-1 limits are exponentially small prefactors; computed with 160 digits:)")
for m in [1,2,3,4,9,16]:
    v=Lpp_mp(m,mp.pi-mp.mpf('1e-20'))
    print("  m=%-3d  L''(u->-1) = %+.10e"%(m,float(v)))
    guard()

# ---------- (b) zeros of P_m ----------
mp.mp.dps=50
print(); print("="*100); print("(b) zeros of P_m(u) = sum_n (I_n/I_0)^m e^{in theta}  (is P_m Laguerre-Polya: all zeros real < -1 ?)")
print("="*100)
def cheb_coeffs_of_P(beta,m,N):
    """monomial coefficients a_k of P(u)=1+2 sum_{n>=1} c_n^m T_n(u),  k=0..N"""
    b=mp.mpf(beta)
    i0=mp.besseli(0,b)
    d=[mp.mpf(1)]+[2*(mp.besseli(n,b)/i0)**m for n in range(1,N+1)]
    # build T_n in monomial coefficients
    a=[mp.mpf(0)]*(N+1)
    Tprev=[mp.mpf(1)]+[mp.mpf(0)]*N       # T_0
    a[0]+=d[0]*Tprev[0]
    if N>=1:
        Tcur=[mp.mpf(0),mp.mpf(1)]+[mp.mpf(0)]*(N-1)  # T_1 = u
        a[0]+=d[1]*Tcur[0]; a[1]+=d[1]*Tcur[1]
    for n in range(2,N+1):
        Tnew=[mp.mpf(0)]*(N+1)
        for k in range(1,N+1):
            Tnew[k]+=2*Tcur[k-1]
        for k in range(N+1):
            Tnew[k]-=Tprev[k]
        for k in range(N+1):
            a[k]+=d[n]*Tnew[k]
        Tprev,Tcur=Tcur,Tnew
    return a
for (beta,m) in [(1,2),(2.3,2),(1,3),(2.3,3),(10,3),(1,4),(2.3,4),(10,4)]:
    N=70 if beta<=2.3 else 110
    a=cheb_coeffs_of_P(beta,m,N)
    # scale: roots are large ( |u| up to ~?) ; use variable u = R w with R chosen by coefficient ratio
    # normalise: divide by a[0]
    a=[a[k]/a[0] for k in range(len(a))]
    try:
        rt=mp.polyroots(a, maxsteps=300, extraprec=60)
    except Exception as e:
        print("  beta=%-5s m=%d : polyroots failed (%s)"%(beta,m,e)); continue
    zr=[mp.re(r) for r in rt]; zi=[abs(mp.im(r)) for r in rt]
    maxrel=max(float(zi[i]/max(mp.mpf(1),abs(zr[i]))) for i in range(len(rt)))
    nneg=sum(1 for r in zr if r<0)
    print("  beta=%-5s m=%d N=%d : #roots=%d  #real<0=%d  max|Im|/|Re| = %.3e  min Re=%+.4f max Re=%+.4f"
          %(beta,m,N,len(rt),nneg,maxrel,float(min(zr)),float(max(zr))))
    # print the 5 roots with largest |Im|
    idx=sorted(range(len(rt)),key=lambda i:-float(zi[i]))[:5]
    for i in idx:
        print("        worst: Re=%.6f Im=%+.3e"%(float(zr[i]),float(mp.im(rt[i]))))
    guard()
print(); print("DONE %.1fs"%(time.time()-t0))
