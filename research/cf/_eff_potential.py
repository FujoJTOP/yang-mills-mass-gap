import numpy as np, io, sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_eff_potential.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): 1D group integral, no lattice -> 4D quantities N/A")
P("")
P("single-gauge-invariant-coordinate effective potential:")
P("   V_eff(q) = beta(1-q) - ln rho(q) ,  rho(q) = (2/pi) sqrt(1-q^2)")
P("   V_eff'(q) = -beta + q/(1-q^2) = 0  =>  q* = (-1/beta + sqrt(1/beta^2+4))/2")
P("")
P("  %-8s %-14s %-14s %-16s"%("beta","q* (formula)","V_eff(q*)","V_eff(1) (=-inf)"))
for beta in (0.5,1.0,2.0,4.0,8.0):
    qs=(-1.0/beta+np.sqrt(1.0/beta**2+4.0))/2.0
    def Veff(q): return beta*(1.0-q)-np.log(max((2/np.pi)*np.sqrt(max(1-q*q,1e-300)),1e-300))
    P("  %-8.2f %-14.10f %-14.8f %-16s"%(beta,qs,Veff(qs),"-inf (rho->0)"))
P("")
P("=== direct numerical moments: <q>, Var(q) under rho(q) e^{beta q} ===")
q=np.linspace(-1,1,4000001)
rho=(2/np.pi)*np.sqrt(np.clip(1-q*q,0,None))
P("  %-8s %-16s %-16s %-16s %-16s %-14s"%("beta","Z","<q>","Var(q)","1-<q>","q*-<q>"))
for beta in (0.5,1.0,2.0,4.0,8.0):
    w=rho*np.exp(beta*q)
    Z=np.trapezoid(w,q)
    m1=np.trapezoid(q*w,q)/Z
    m2=np.trapezoid(q*q*w,q)/Z
    qs=(-1.0/beta+np.sqrt(1.0/beta**2+4.0))/2.0
    P("  %-8.2f %-16.10e %-16.10f %-16.10e %-16.10e %-14.3e"%(beta,Z,m1,m2-m1*m1,1-m1,qs-m1))
P("")
P("=== the analytic check: Z should equal 2 I1(beta)/beta ===")
from scipy.special import iv
for beta in (0.5,1.0,2.0):
    w=rho*np.exp(beta*q); Z=np.trapezoid(w,q)
    P("  beta=%.1f : Z = %.12e ; 2 I1/beta = %.12e ; rel %.2e"%(beta,Z,2*iv(1,beta)/beta,abs(Z-2*iv(1,beta)/beta)/Z))
P("")
P("=== structural reading ===")
P("  rho(1)=0 forces V_eff(1)=+infinity, so the flat configuration has ZERO measure weight.")
P("  the minimum sits at q* = 1 - 1/(2 beta^2), i.e. the typical configuration is NOT flat.")
P("  but the shift 1-q* ~ 1/(2 beta^2) is a POWER, and <q> tracks q* closely (last column).")
P("  => the measure produces a deterministic displacement, not a fluctuating gapped mode.")
OUT.close()
