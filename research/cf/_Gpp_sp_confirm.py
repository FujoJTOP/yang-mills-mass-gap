import numpy as np, io, sys
from scipy.special import iv
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_Gpp_sp_confirm.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
tr=getattr(np,'trapezoid',None) or getattr(np,'trapz')
P("dimcheck (CLAUDE.md 7.7): continuous SU(2) ; single plaquette = 1 class angle ; dimension-free")
P("  confirm the closed form with h=0.05 (Delta Z ~ 6e-5, visible)")
P("  G''(0) = 2 beta (e^{-2 beta}-1)/(pi I_1(beta))")
P("")
P("%-8s %-14s %-14s %-14s"%("beta","G'' closed","G'' numeric h=.05","rel err"))
for beta in (0.5,1.0,2.0,2.5,4.0):
    Z0=(np.pi/beta)*iv(1,beta)
    G2=2.0*(np.exp(-2*beta)-1.0)/Z0
    def Zf(e):
        th=np.linspace(e,np.pi+e,1200001)
        return tr(np.exp(-beta*(1-np.cos(th)))*np.sin(th)**2,th)
    h=0.05
    Zm=Zf(-h); Z0n=Zf(0.0); Zp=Zf(h)
    Gnum=(np.log(Zp)-2*np.log(Z0n)+np.log(Zm))/(h*h)
    P("%-8.3f %-14.6e %-14.6e %-14.4f"%(beta,G2,Gnum,abs(Gnum/G2-1)))
P("")
P("  the closed form is derived analytically:")
P("    Z(eps)=int_eps^{pi+eps} f(th) dth  =>  Z'(eps)=f(pi+eps)-f(eps)")
P("    f(th)=e^{-beta(1-cos th)} sin^2 th")
P("    f(pi+eps)=e^{-beta(1+cos eps)} sin^2 eps ,  f(eps)=e^{-beta(1-cos eps)} sin^2 eps")
P("    => Z'(0)=0 , Z''(0)=2(e^{-2 beta}-1) < 0")
P("  => G''(0) = Z''(0)/Z(0) = 2 beta (e^{-2 beta}-1)/(pi I_1) < 0  for every beta.")
