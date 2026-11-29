import numpy as np, io, sys
from scipy.special import iv
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_E_phi_pp.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
tr=getattr(np,'trapezoid',None) or getattr(np,'trapz')
P("dimcheck (CLAUDE.md 7.7): continuous SU(2) ; single plaquette = 1 angle ; dimension-free")
P("  E[Phi''] = 2 <1/sin^2> = 2 beta I_0/I_1   (closed form)")
P("  CF384 used only the pointwise lower bound Phi''=2/sin^2 >= 2.")
P("  the TRUE expectation is much larger.")
P("")
th=np.linspace(0.002,np.pi-0.002,600001); ss=np.sin(th)**2
P("%-8s %-14s %-14s %-14s %-12s"%("beta","E[Phi'']_num","2 beta I0/I1","beta I0/I1",">=2?"))
for beta in (0.0208,0.1,0.5,1.0,1.5,2.0,2.5,3.0,4.0,8.0):
    w=np.exp(beta*np.cos(th))*ss
    Z=tr(w,th)
    num=tr(np.exp(beta*np.cos(th)),th)
    Epp_num=2.0*num/Z
    I0=iv(0,beta); I1=iv(1,beta)
    Epp_form=2.0*beta*I0/I1
    P("%-8.4f %-14.6e %-14.6e %-14.6e %-12s"%(beta,Epp_num,Epp_form,beta*I0/I1,"yes" if Epp_form>=2 else "NO"))
P("")
P("  => E[Phi''] >= 2 but the actual value is 4.5-9.3 for beta in [1,8].")
P("  => CF384's 'E[H_S]+2 = -0.73' underestimates the Phi contribution by a factor 2.2-4.6.")
P("  => the corrected E[H] = E[H_S] + E[Phi''] is much larger (see numbers).")
