# -*- coding: utf-8 -*-
# C2ATTACK-31: (log P_m)'' <= 0 on (-1,1),  P_m(u)=sum_{n in Z}(I_n/I_0)^m e^{in theta}, u=cos theta
# Vectorised numpy evaluation + mpmath verification at the argmax (tiny values).
import time
t0=time.time()
def guard(lim=200.0):
    if time.time()-t0 > lim:
        print("TIME GUARD: aborting at %.0fs" % (time.time()-t0)); raise SystemExit(3)
import numpy as np
import mpmath as mp

EST_PEAK = 400*400*8
print("EST PEAK: %.3f MB" % (EST_PEAK/1e6))
assert EST_PEAK < 3e9

BETAS=[0.1,1,2.3,10,50]; MS=[1,2,3,4,9,16]

def coeffs_np(beta,m,N):
    from scipy.special import ive
    n=np.arange(N+1)
    c=ive(n,beta)/ive(0,beta)
    d=np.empty(N+1); d[0]=1.0; d[1:]=2.0*c[1:]**m
    return d

def prof_np(d, th):
    """returns P,Pth,Pthth on grid th (array)."""
    N=len(d)-1; n=np.arange(1,N+1)
    C=np.cos(np.outer(th,n)); S=np.sin(np.outer(th,n))
    P=1.0+C@d[1:]
    D1=-(S*(n[None,:]*d[1:][None,:])).sum(1)
    D2=-(C*((n*n)[None,:]*d[1:][None,:])).sum(1)
    return P,D1,D2

def Lpp_np(d,th):
    P,D1,D2=prof_np(d,th)
    H1=D1/P; H2=D2/P-H1*H1
    s=np.sin(th); c=np.cos(th)
    return (H2*s-H1*c)/s**3

def coeffs_mp(beta,m,N):
    i0=mp.besseli(0,beta)
    d=[mp.mpf(1)]
    for n in range(1,N+1):
        d.append(2*(mp.besseli(n,beta)/i0)**m)
    return d

def Lpp_mp(d,theta):
    N=len(d)-1
    P=mp.mpf(1);D1=mp.mpf(0);D2=mp.mpf(0)
    for n in range(1,N+1):
        cn=mp.cos(n*theta); sn=mp.sin(n*theta)
        P+=d[n]*cn; D1-=d[n]*n*sn; D2-=d[n]*n*n*cn
    H1=D1/P; H2=D2/P-H1*H1
    s=mp.sin(theta); c=mp.cos(theta)
    return (H2*s-H1*c)/s**3

mp.mp.dps=40
print("="*100)
print("SECTION A: theta-formula vs u-Chebyshev formula (mpmath, 40 digits)")
print("="*100)
def Lpp_cheb_mp(d,u):
    N=len(d)-1
    P=mp.mpf(1);P1=mp.mpf(0);P2=mp.mpf(0)
    Tprev=mp.mpf(1);Tcur=u;Uprev=mp.mpf(0);Ucur=mp.mpf(1)
    for n in range(1,N+1):
        if n==1: T=u;U=mp.mpf(1)
        else:
            T=2*u*Tcur-Tprev; U=2*u*Ucur-Uprev
            Tprev,Tcur=Tcur,T; Uprev,Ucur=Ucur,U
        P+=d[n]*T; P1+=d[n]*n*U
        P2+=d[n]*(u*n*U-n*n*T)/(1-u*u)
    return P2/P-(P1/P)**2
for (beta,m) in [(1,2),(2.3,3),(10,4),(0.5,9),(20,9),(50,2)]:
    d=coeffs_mp(beta,m,110)
    err=mp.mpf(0)
    for j in range(1,10):
        th=mp.pi*j/11; u=mp.cos(th)
        a=Lpp_mp(d,th); b=Lpp_cheb_mp(d,u)
        err=max(err,abs(a-b))
    print("  beta=%-5s m=%-3d  max |theta-form - cheb-form| = %.3e"%(beta,m,float(err)))
    guard()
print()
print("="*100)
print("SECTION B: required table   max_u (log P_m)''   and endpoint limits")
print("="*100)
NT=140; NG=1200
rows={}
for beta in BETAS:
    for m in MS:
        d=coeffs_np(beta,m,NT)
        th=np.pi*(np.arange(NG)+0.5)/NG
        v=Lpp_np(d,th)
        j=int(np.argmax(v)); vmax=v[j]; thb=th[j]
        # parabolic refine
        h=mp.pi/NG if False else np.pi/NG
        if 0<j<NG-1:
            y0,y1,y2=v[j-1],v[j],v[j+1]
            den=(y0-2*y1+y2)
            if den!=0:
                step=0.5*(y0-y2)/den
                thb=th[j]+step*h
                vmax=y1-0.25*(y0-y2)*step
        # high precision at the argmax
        dm=coeffs_mp(beta,m,NT)
        vhp=Lpp_mp(dm,mp.mpf(str(thb)))
        v1=Lpp_mp(dm,mp.mpf('1e-10'))
        vm1=Lpp_mp(dm,mp.pi-mp.mpf('1e-10'))
        rows[(beta,m)]=(vhp,mp.cos(mp.mpf(str(thb))),v1,vm1)
        print("  beta=%-5s m=%-3d  max=%+.12e (hp)  at u=%+.6f  |  u->+1: %+.6e  u->-1: %+.6e"
              %(beta,m,float(vhp),float(mp.cos(mp.mpf(str(thb)))),float(v1),float(vm1)))
        guard()
print()
print("Compact: rows beta, cols m")
print("  beta\\m "+"".join("%-15d"%m for m in MS))
for beta in BETAS:
    print("  %-6s"%beta+"".join("%-15.6e"%float(rows[(beta,m)][0]) for m in MS))

print()
print("="*100)
print("SECTION D: literal one-sided version  sum_{n>=0} c_n^m T_n = (P_m+1)/2")
print("="*100)
for beta in [0.1,1,2.3,10,50]:
    i0=mp.besseli(0,beta)
    best=mp.mpf(-1); bu=None
    for j in range(1,400):
        u=mp.mpf(-1)+2*mp.mpf(j)/400
        E=mp.e**(beta*u); hh=E/(E+i0)
        v=beta*beta*hh*(1-hh)
        if v>best: best,bu=v,u
    print("  beta=%-5s m=1: max (log P^1s)'' = %+.8e at u=%+.4f  (=beta^2/4 at h=1/2)"%(beta,float(best),float(bu)))
print()
print("DONE %.1fs"%(time.time()-t0))
