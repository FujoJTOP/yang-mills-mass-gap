import numpy as np, io, sys
from scipy.special import iv
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_influence_ceiling.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): continuous SU(2) ; S^3 vMF ; d_s=3 -> 3+1D")
P("  (A) TV(0,delta) : small-delta linear law and LARGE-delta saturation")
P("  (B) the influence ceiling: c(beta) <= N_eff * TV(0,2beta)")
P("      small beta:  beta_D = 3 pi /(4 N_eff)      (TV ~ 2 delta/(3 pi))")
P("      large beta:  TV -> 1  =>  c -> N_eff  =>  Dobrushin holds for ALL beta iff N_eff = 1")
P("  (C) contrast with the L^2 route: conditional Poincare constant SHRINKS with beta (CF406)")
P("EST PEAK: ~0.2 GB")
nt,nz=801,161
tt=np.linspace(-1,1,nt); dt=tt[1]-tt[0]
zz=np.linspace(-1,1,nz); dz=zz[1]-zz[0]
T=tt[:,None]*np.ones((1,nz)); Z=zz[None,:]*np.ones((nt,1))
R=np.sqrt(np.maximum(1-T*T,0)); U1=R*Z
WT=((2/np.pi)*R*dt)*(0.5*dz); WT/=np.sum(WT)
def logZ(k): return np.log(2*np.pi**2) if k<1e-12 else np.log(4*np.pi**2*iv(1,k)/k)
def TV0(delta):
    if delta<1e-14: return 0.0
    d=np.abs(np.exp(-logZ(0.0))-np.exp(delta*U1-logZ(delta)))
    return np.pi**2*np.sum(d*WT)
P("")
P("  (A) TV(0,delta):  %-10s %-14s %-14s"%("delta","TV","2d/(3pi)"))
for dd in (0.01,0.1,0.3,1.0,3.0,10.0,30.0,100.0):
    P("      %-8.2f %-14.6f %-14.6f"%(dd,TV0(dd),2*dd/(3*np.pi)))
P("")
P("  (B) ceiling table:  c = N*TV(0,2 beta)")
P("%-9s %-13s %-13s %-13s %-13s"%("beta","N=1","N=2","N=4","N=15"))
def c(b,N): return N*TV0(2*b)
for b in (0.02,0.1,0.5,1.0,2.5,5.0,20.0):
    P("%-9.2f %-13.4f %-13.4f %-13.4f %-13.4f"%(b,c(b,1),c(b,2),c(b,4),c(b,15)))
P("")
P("  (C) conditional Poincare constant of the single link (CF406): DECREASING in gamma")
P("      gamma    c(gamma)")
for g,cc in ((0,0.33333),(2.5,0.27494),(20,0.08873),(160,0.028995)):
    P("      %-8.1f %-10.6f"%(g,cc))
P("")
P("  CONCLUSION (structural):")
P("    * influence/TV route: needs N_eff=1 for all beta; N_eff=15 gives beta_D=pi/20")
P("    * L^2/conditional-Poincare route: constant <= 1/3 and DECREASING => the two routes")
P("      have OPPOSITE behaviour at large beta.  The TV route dies, the L^2 route gets BETTER.")
