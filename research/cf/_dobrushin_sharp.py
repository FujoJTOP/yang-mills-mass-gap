import numpy as np, io, sys
from scipy.special import iv
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_dobrushin_sharp.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
import time; t0=time.time()
P("dimcheck (CLAUDE.md 7.7): continuous SU(2) ; S^3 vMF ; d_s=3 -> 3+1D ; N_adj=15")
P("  FIXED: weight = (2/pi)sqrt(1-t^2) Dt * (1/2) dz ,  z uniform on [-1,1]")
P("  u = (t, sqrt(1-t^2) z, rest) ;  u.A = kap t ;  u.B = B0 t + B1 sqrt(1-t^2) z")
P("  TV = pi^2 * E_Haar|p_A - p_B|")
P("EST PEAK: ~0.1 GB")
nt,nz=601,121
tt=np.linspace(-1,1,nt); dt=tt[1]-tt[0]
zz=np.linspace(-1,1,nz); dz=zz[1]-zz[0]
T=tt[:,None]*np.ones((1,nz)); Z=zz[None,:]*np.ones((nt,1))
R=np.sqrt(np.maximum(1-T*T,0)); U1=R*Z
WT=((2/np.pi)*R*dt)*(0.5*dz)
P("  weight sum = %.10f (should be 1)"%np.sum(WT))
def logZ(k): return np.log(2*np.pi**2) if k<1e-12 else np.log(4*np.pi**2*iv(1,k)/k)
def TV(kap,delta,theta):
    B0=kap+delta*np.cos(theta); B1=delta*np.sin(theta)
    kb=np.hypot(B0,B1)
    d=np.abs(np.exp(kap*T-logZ(kap))-np.exp(B0*T+B1*U1-logZ(kb)))
    return np.pi**2*np.sum(d*WT)
P("")
P("  sanity TV(0,d) vs 2d/(3pi):")
for dd in (0.01,0.05,0.2):
    v=TV(0.0,dd,np.pi/2); P("    d=%.3f TV=%.8e  2d/(3pi)=%.8e ratio=%.4f"%(dd,v,2*dd/(3*np.pi),v/(2*dd/(3*np.pi))))
def supTV(beta):
    d=2*beta; best=0.0
    for frac in (0.0,0.2,0.4,0.6,0.8,1.0):
        kap=6*beta*frac
        for th in (0.0,np.pi/6,np.pi/3,np.pi/2,2*np.pi/3,5*np.pi/6,np.pi):
            v=TV(kap,d,th)
            if v>best: best=v
    return best
def c(b): return 15*supTV(b)
P("")
P("%-9s %-14s %-12s"%("beta","15*supTV","c<1?"))
for b in (0.02,0.05,0.10,0.14,0.15,0.155,0.16,0.17,0.20):
    P("%-9.4f %-14.6f %-12s"%(b,c(b),"YES" if c(b)<1 else "no"))
lo,hi=0.10,0.30
for _ in range(24):
    mid=0.5*(lo+hi)
    if c(mid)<1: lo=mid
    else: hi=mid
P("")
P("  SHARP threshold beta_D = %.6f"%lo)
P("  SZZ 1/48 = 0.02083 ; ratio = %.2fx"%(lo/(1/48)))
P("  small-beta law: c = 15*(2*2b)/(3pi) = 20b/pi  => beta_D = pi/20 = %.6f"%(np.pi/20))
P("  elapsed %.1fs"%(time.time()-t0))
