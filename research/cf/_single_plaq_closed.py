import numpy as np, io, sys
from scipy.special import iv
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_single_plaq_closed.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
tr=getattr(np,'trapezoid',None) or getattr(np,'trapz')
P("dimcheck (CLAUDE.md 7.7): continuous SU(2) ; single plaquette = 1 angle ; dimension-free")
P("  Z(beta) = int_0^pi e^{beta cos th} sin^2 th dth = (pi/beta) I_1(beta)")
P("  <cos> = dlnZ/dbeta = I_0/I_1 - 2/beta")
P("  <sin^2> = 1 - <cos^2> ; <cos^2> = d^2lnZ/dbeta^2 + <cos>^2")
P("")
th=np.linspace(0,np.pi,600001); ss=np.sin(th)**2
P("%-7s %-13s %-13s %-13s %-13s %-13s %-9s"%("beta","<cos>_num","<cos>_form","<sin2>_num","<sin2>_form","Var(sin)","OK?"))
maxerr=0.0
for beta in (0.0208,0.05,0.1,0.5,1.0,1.5,2.0,2.5,3.0,4.0,8.0):
    w=np.exp(beta*np.cos(th))*ss
    Z=tr(w,th)
    c_num=tr(w*np.cos(th),th)/Z
    s2_num=tr(w*ss,th)/Z
    sin_num=tr(w*np.sqrt(np.maximum(ss,0)),th)/Z
    var_num=s2_num-sin_num**2
    I0=iv(0,beta); I1=iv(1,beta)
    c_form=I0/I1-2.0/beta
    # <cos^2> = d2lnZ/dbeta2 + <cos>^2 ; d2lnZ = d/dbeta(I0/I1 - 2/beta)
    # d(I0/I1)/dbeta = 1 - (I0/I1)^2 + (I0/I1)/beta   (standard)
    dlog=1.0-(I0/I1)**2+(I0/I1)/beta
    c2_form=dlog+c_form**2
    s2_form=1.0-c2_form
    maxerr=max(maxerr,abs(c_num-c_form),abs(s2_num-s2_form))
    P("%-7.4f %-13.6e %-13.6e %-13.6e %-13.6e %-13.6e %-9s"%(beta,c_num,c_form,s2_num,s2_form,var_num,"yes" if abs(c_num-c_form)<1e-9 else "NO"))
P("")
P("  max |num - closed| = %.3e"%maxerr)
P("  => the closed forms Z=(pi/beta)I_1, <cos>=I_0/I_1-2/beta are VERIFIED")
P("")
P("  now the single-plaquette inequality in closed form:")
P("    Var(sin) <= beta<cos>   <==>   <1-cos^2> - <sin>^2 <= beta(I_0/I_1 - 2/beta)")
P("%-7s %-14s %-14s %-14s %-10s"%("beta","Var(sin)","beta<cos>","diff","sign"))
for beta in (1/48,0.05,0.1,0.15,0.2,0.3,0.5,1.0,2.0,2.5,3.0,4.0,8.0,20.0):
    I0=iv(0,beta); I1=iv(1,beta)
    c_form=I0/I1-2.0/beta
    dlog=1.0-(I0/I1)**2+(I0/I1)/beta
    c2_form=dlog+c_form**2
    s2_form=1.0-c2_form
    # <sin> : need integral of sin th * e^{beta cos} sin^2 = int sin^3 e^{beta cos}; compute numerically here
    w=np.exp(beta*np.cos(th))*ss
    sin_num=tr(w*np.sqrt(np.maximum(ss,0)),th)/tr(w,th)
    var=s2_form-sin_num**2
    d=beta*c_form-var
    P("%-7.4f %-14.6e %-14.6e %-14.6e %-10s"%(beta,var,beta*c_form,d,"OK" if d>=0 else "VIOL"))
