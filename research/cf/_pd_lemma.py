import numpy as np, io, sys
from scipy.special import iv
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_pd_lemma.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): no lattice here -- pure SU(2) representation theory (lemma for C-1)")
P("")
P("=== LEMMA: f_s(h)=e^{s Re tr h} is positive-definite on SU(2), s>=0 ===")
P("    character expansion  f_s = sum_j c_j chi_j ,  chi_j(theta)=sin((2j+1)theta)/sin(theta)")
P("    orthogonality: int_0^pi sin^2(theta) chi_j chi_k dtheta = (pi/2) delta_jk")
P("    => c_j = (2/pi) int_0^pi e^{s cos theta} sin((2j+1)theta) sin(theta) dtheta")
P("    claim: c_j = (2(2j+1)/s) I_{2j+1}(s)  > 0")
P("")
th=np.linspace(0,np.pi,400001)
sinth=np.sin(th)
for s in (0.2,1.0,2.0,4.0,8.0):
    f=np.exp(s*np.cos(th))
    P("  s=%.1f"%s)
    worst=None
    for j in range(0,8):
        chi=np.sin((2*j+1)*th)/np.where(sinth>0,sinth,1.0)
        quadr=np.trapezoid(f*chi*sinth,th)*(2/np.pi)
        pred=(2*(2*j+1)/s)*iv(2*j+1,s)
        rel=abs(quadr-pred)/abs(pred) if pred!=0 else 0.0
        if worst is None or rel>worst: worst=rel
        P("     j=%-2d  c_j(quadrature)=%-18.12e  c_j(formula)=%-18.12e  rel=%.2e  positive=%s"%(
            j,quadr,pred,rel,pred>0))
    # reconstruct
    rec=np.zeros_like(th)
    for j in range(0,40):
        rec+= ((2*(2*j+1)/s)*iv(2*j+1,s))*np.sin((2*j+1)*th)/np.where(sinth>0,sinth,1.0)
    P("     reconstruction max|sum_j c_j chi_j - e^{s cos}| = %.3e  (40 terms)"%np.max(np.abs(rec-f)))
    P("")
P("=== all coefficients positive for every s>0 ? ===")
allpos=True
for s in (0.05,0.1,0.5,1,2,4,8,16,32):
    for j in range(0,30):
        if (2*(2*j+1)/s)*iv(2*j+1,s) <= 0: allpos=False
P("  yes: %s  (I_n(s)>0 for s>0, n>=0)"%allpos)
P("")
P("=== consequence ===")
P("  f_s Iis a sum of positive multiples of characters (positive-definite)  =>  f_s is positive-definite on SU(2).")
P("  product of pd functions on the same / different coordinates is pd (Schur).")
P("  Phi(D)=e^{beta sum_l Re tr D_l} = prod_l f_{beta}(D_l)  =>  Phi is pd on SU(2)^{N_L}.")
P("  (x,y) -> Phi(x y^{-1}) is a positive-definite KERNEL; averaging over gauge automorphisms preserves it")
P("  =>  K >= 0.")
OUT.close()
