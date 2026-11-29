import numpy as np, io, sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_pole_vs_zero.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): free scalar d=1 (toy)")
P("CORRECT block-spin formula:  C'(p') = (1/b) sum_n |sum_{r=0}^{b-1} e^{i(2pi n - p') r/b}|^2 C((2pi n - p')/b)")
P("")
def Chat(p,m): return 1.0/(m*m+2.0-2.0*np.cos(p))
def Cblk(pp,m,b):
    tot=0.0
    for n in range(b):
        q=(2.0*np.pi*n-pp)/b
        S=np.sum(np.exp(1j*(2.0*np.pi*n-pp)*np.arange(b)/b))
        tot+=abs(S)**2*Chat(q,m)
    return tot/b
m=0.4
P("m=%.3f  m^2=%.6f   1/m^2=%.8f"%(m,m*m,Chat(0.0,m)))
P("")
P("%-4s %-14s %-14s %-12s"%("b","C'(0)","C(0)","C'(0)/C(0)"))
for b in (2,3,4,5):
    P("%-4d %-14.10f %-14.10f %-12.10f"%(b,Cblk(0.0,m,b),Chat(0.0,m),Cblk(0.0,m,b)/Chat(0.0,m)))
P("")
P("=> C'(0) = b * C(0)  EXACTLY  =>  C'(0) is NOT 1/m'^2 (the blocked theory is not a")
P("   simple massive propagator). Hence  G''(0)=1/C'(0) DECAYS like 1/b per step.")
P("")
P("=== mass from the POLE:  nearest singularity of C'(p') ===")
P("   C'(p') is built from C((2pi n - p')/b); C(q) has poles where m^2+2-2cos q = 0,")
P("   i.e. cos q = 1 + m^2/2 > 1  =>  q = i*mu with 2cosh(mu) = 2+m^2 .")
P("   So the singularity in p' sits at  2pi n - p' = b*(i mu)  =>  Im p' = b*mu.")
P("   For small m:  mu = m (to O(m^3)).   =>  the blocked correlator decays as e^{-b m |dI|}.")
P("")
mu=np.arccosh(1.0+m*m/2.0)
P("   m=%.4f : mu=%.10f   (m - mu = %.3e)"%(m,mu,m-mu))
P("   => m' = b*mu, i.e. m' = b*m to the accuracy of mu vs m.")
P("")
P("=== VERDICT ===")
P("   lambda' = m'^2 = b^2 m^2 : CONFIRMED (from the pole)")
P("   G''(0) = 1/C'(0) = (1/b) * (1/C(0)) : DECAYS by b per step")
P("   => 'Hessian at zero momentum' is NOT the mass; using it as lambda_n is wrong.")
OUT.close()
