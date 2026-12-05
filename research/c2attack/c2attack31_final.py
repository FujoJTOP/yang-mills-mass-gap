# -*- coding: utf-8 -*-
# C2ATTACK-31 part 6: (i) beta=50 rows at dps=150 with continued-fraction coefficients (fast)
#                     (ii) exact endpoint value L''(1) (positive sums only -> no cancellation)
#                     (iii) wide sign scan m=1..30, beta log grid (numpy), endpoint analytic check
import time, numpy as np
t0=time.time()
def guard(lim=230):
    if time.time()-t0>lim: print("TIME GUARD %.0fs"%(time.time()-t0)); raise SystemExit(3)
EST_PEAK=3000*3000*8
print("EST PEAK: %.1f MB"%(EST_PEAK/1e6)); assert EST_PEAK<3e9
import mpmath as mp

def ratios(beta,N,dps=60):
    """r_n = I_{n+1}/I_n via continued fraction  r_n = 1/(2(n+1)/beta + r_{n+1}), backward."""
    mp.mp.dps=dps
    b=mp.mpf(beta)
    r=[mp.mpf(0)]*(N+2)
    for n in range(N,-1,-1):
        r[n]=1/(2*(n+1)/b + r[n+1])
    return r
def cs_from_ratios(r,N):
    c=[mp.mpf(1)]
    for n in range(1,N+1):
        c.append(c[-1]*r[n-1])
    return c

print("="*100); print("(i) beta=50, dps=150: coefficients via CF; L'' profile on theta grid; exact endpoint L''(1)")
print("="*100)
mp.mp.dps=150
N=240
r=ratios(50,N,dps=150)
c=cs_from_ratios(r,N)
print("  c_1=%.10f  c_10=%.6e  c_50=%.6e  c_100=%.6e  (CF check: c_n decreasing? %s)"
      %(float(c[1]),float(c[10]),float(c[50]),float(c[100]),
        all(c[n]>c[n+1] for n in range(1,N))))
def Lpp(m,theta):
    P=mp.mpf(1);D1=mp.mpf(0);D2=mp.mpf(0)
    for n in range(1,N+1):
        cn=c[n]**m
        if cn==0: continue
        P+=2*cn*mp.cos(n*theta); D1-=2*cn*n*mp.sin(n*theta); D2-=2*cn*n*n*mp.cos(n*theta)
    H1=D1/P; H2=D2/P-H1*H1
    s=mp.sin(theta); co=mp.cos(theta)
    return (H2*s-H1*co)/s**3
def Lpp_endpoint(m):
    """u=1 : L'' = [P''(0)+P''''(0)]/(3P(0)) - (P''(0)/P(0))^2 ; all sums positive."""
    P=mp.mpf(1); S2=mp.mpf(0); S4=mp.mpf(0)
    for n in range(1,N+1):
        cn=c[n]**m
        if cn==0: continue
        P+=2*cn; S2+=n*n*cn; S4+=n**4*cn
    P2=-2*S2; P4=2*S4
    return (P2+P4)/(3*P)-(P2/P)**2
print()
print("  m     L''(u->+1) exact       max over theta grid        argmax u")
for m in [1,2,3,4,9,16]:
    v1=Lpp_endpoint(m)
    best=-mp.inf; bth=None
    for j in range(1,60):
        th=mp.pi*mp.mpf(j)/60
        v=Lpp(m,th)
        if v>best: best,bth=v,th
    print("  %-4d  %+.12e    %+.12e    u=%+.5f"%(m,float(v1),float(best),float(mp.cos(bth))))
    guard()
print()
print("  deep tail (theta near pi), dps=150:")
for m in [1,2,3,4,9,16]:
    v=Lpp(m,mp.pi-mp.mpf('0.02'))
    print("  m=%-3d  L''(theta=pi-0.02) = %+.8e"%(m,float(v)))
    guard()

print(); print("="*100)
print("(ii) exact endpoint L''(u=1) for a grid:  is it <0 for all m>=2 ?  (numpy float64, positive sums)")
print("="*100)
from scipy.special import ive
def endpoint_np(beta,m,N=400):
    n=np.arange(N+1); cn=(ive(n,beta)/ive(0,beta))**m
    P=1+2*cn[1:].sum(); S2=(n[1:]**2*cn[1:]).sum(); S4=(n[1:]**4*cn[1:]).sum()
    P2=-2*S2; P4=2*S4
    return (P2+P4)/(3*P)-(P2/P)**2
print("  m\\beta " + "".join("%-12g"%b for b in [0.01,0.1,1,2.3,10,50,100]))
for m in [1,2,3,4,9,16,25]:
    print("  %-6d"%m + "".join("%-12.3e"%endpoint_np(b,m) for b in [0.01,0.1,1,2.3,10,50,100]))

print(); print("="*100)
print("(iii) wide interior scan (numpy): max_u (log P_m)'' for m=1..20, beta in log grid; flag >1e-10")
print("="*100)
def Lpp_np(d,th):
    N=len(d)-1; n=np.arange(1,N+1)
    C=np.cos(np.outer(th,n)); S=np.sin(np.outer(th,n))
    P=1.0+C@d[1:]
    D1=-(S*(n[None,:]*d[1:][None,:])).sum(1)
    D2=-(C*((n*n)[None,:]*d[1:][None,:])).sum(1)
    H1=D1/P; H2=D2/P-H1*H1
    s=np.sin(th); co=np.cos(th)
    return (H2*s-H1*co)/s**3
bgrid=[10**(x) for x in np.arange(-2,2.001,0.25)]
th=np.pi*(np.arange(1500)+0.5)/1500
worst=-1e9; wpt=None; flags=[]
for m in range(1,21):
    for beta in bgrid:
        n=np.arange(0,260); cn=(ive(n,beta)/ive(0,beta))**m
        d=np.empty(261); d[0]=1.0; d[1:]=2*cn[1:]
        v=Lpp_np(d,th)
        if not np.all(np.isfinite(v)): continue
        mx=float(np.nanmax(v))
        if mx>worst: worst,wpt=mx,(m,beta)
        if mx>1e-10: flags.append((m,beta,mx))
    guard()
print("  worst interior max = %+.6e at (m,beta)=%s"%(worst,str(wpt)))
if flags:
    print("  *** POSITIVE above 1e-10 at:",flags[:20])
else:
    print("  no positive value above 1e-10 anywhere in scan")
print(); print("DONE %.1fs"%(time.time()-t0))
