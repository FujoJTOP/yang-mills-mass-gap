import numpy as np, io, sys
from scipy.special import iv
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_Gpp_single_plaquette.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
tr=getattr(np,'trapezoid',None) or getattr(np,'trapz')
P("dimcheck (CLAUDE.md 7.7): continuous SU(2) ; single plaquette = 1 class angle ; dimension-free")
P("  EXACT shape curvature on the single plaquette:")
P("    Z(eps) = int_eps^{pi+eps} e^{-beta(1-cos th)} sin^2 th dth")
P("    Z'(eps) = sin^2 eps [ e^{-beta(1+cos eps)} - e^{-beta(1-cos eps)} ]")
P("    Z''(0) = 2(e^{-2 beta}-1) ,  G''(0) = Z''(0)/Z(0) = 2 beta (e^{-2 beta}-1)/(pi I_1)")
P("")
P("%-8s %-14s %-14s %-14s"%("beta","G'' closed","G'' numeric","Z''(0)"))
h=1e-4
for beta in (0.5,1.0,1.5,2.0,2.5,3.0,4.0,8.0):
    Z0=(np.pi/beta)*iv(1,beta)
    G2=2.0*(np.exp(-2*beta)-1.0)/Z0
    # numeric via Z(eps) directly
    def Zf(e):
        th=np.linspace(e,np.pi+e,400001)
        return tr(np.exp(-beta*(1-np.cos(th)))*np.sin(th)**2,th)
    Zm=Zf(-h); Z0n=Zf(0.0); Zp=Zf(h)
    Gnum=(np.log(Zp)-2*np.log(Z0n)+np.log(Zm))/(h*h)
    P("%-8.3f %-14.6e %-14.6e %-14.6e"%(beta,G2,Gnum,2.0*(np.exp(-2*beta)-1.0)))
P("")
P("  G''(0) < 0 for every beta: the single-plaquette shape curvature is NEGATIVE.")
P("  |G''|: beta=2.5 -> 0.628 ; beta=1 -> ?  (see table)")
P("  compare with the repo's |G''| ~ 0.08 : the single plaquette is 8x more negative.")
P("  => the multi-plaquette coupling (Phi, W) is what lifts it.")
