# -*- coding: utf-8 -*-
# C2ATTACK-31 part 7: wide sign scan (fixed) + endpoint inequality margins
import time, numpy as np
t0=time.time()
EST_PEAK=3000*3000*8
print("EST PEAK: %.1f MB"%(EST_PEAK/1e6)); assert EST_PEAK<3e9
from scipy.special import ive

def Lpp(d,th):
    N=len(d)-1; n=np.arange(1,N+1)
    C=np.cos(np.outer(th,n)); S=np.sin(np.outer(th,n))
    P=1.0+C@d[1:]
    D1=-(S*(n[None,:]*d[1:][None,:])).sum(1)
    D2=-(C*((n*n)[None,:]*d[1:][None,:])).sum(1)
    H1=D1/P; H2=D2/P-H1*H1
    s=np.sin(th); co=np.cos(th)
    return (H2*s-H1*co)/s**3

def endpoint(beta,m,N=420):
    n=np.arange(N+1); cn=(ive(n,beta)/ive(0,beta))**m
    P=1+2*cn[1:].sum(); S2=(n[1:]**2*cn[1:]).sum(); S4=(n[1:]**4*cn[1:]).sum()
    P2=-2*S2; P4=2*S4
    return (P2+P4)/(3*P)-(P2/P)**2

print("="*100)
print("wide scan: m=1..20, beta in log grid; interior grid max vs exact endpoint value")
print("="*100)
bgrid=[10**(x) for x in np.arange(-2,2.001,0.25)]
th=np.pi*(np.arange(1200)+0.5)/1200
worst=-1e9; wpt=None; flags=[]; bad=[]
for m in range(1,21):
    for beta in bgrid:
        N=300 if beta<20 else 380
        n=np.arange(0,N+1); cn=(ive(n,beta)/ive(0,beta))**m
        d=np.empty(N+1); d[0]=1.0; d[1:]=2*cn[1:]
        v=Lpp(d,th)
        if not np.all(np.isfinite(v)): continue
        mx=float(np.nanmax(v)); ep=endpoint(beta,m)
        if mx>worst: worst,wpt=mx,(m,beta)
        if mx>1e-10: flags.append((m,beta,round(mx,12)))
        if mx>ep+1e-9*max(1,abs(ep)): bad.append((m,beta,round(mx,6),round(ep,6)))
print("  worst interior max = %+.6e at (m,beta)=%s"%(worst,str(wpt)))
print("  positives >1e-10 : %s"%("NONE" if not flags else flags[:10]))
print("  interior max exceeding endpoint value (grid artefacts?): %s"%("NONE" if not bad else bad[:10]))

print()
print("="*100)
print("endpoint inequality margins:  G := 3 S2^2 - (S4-S2)(1+2 S0)   (need G>=0)")
print("="*100)
print("  m\\beta "+"".join("%-12g"%b for b in [0.1,1,2.3,10,50]))
def G(beta,m,N=420):
    n=np.arange(N+1); cn=(ive(n,beta)/ive(0,beta))**m
    S0=cn[1:].sum(); S2=(n[1:]**2*cn[1:]).sum(); S4=(n[1:]**4*cn[1:]).sum()
    return 3*S2*S2-(S4-S2)*(1+2*S0)
for m in [1,2,3,4,9,16,25,40]:
    print("  %-6d"%m+"".join("%-12.4e"%G(b,m) for b in [0.1,1,2.3,10,50]))
print()
print("  (m=1 must be exactly 0 ; check ratio G(m=2)/G(m=1)... m=1 G values printed as noise)")
print("DONE %.1fs"%(time.time()-t0))
