import numpy as np, io, sys
from scipy.special import iv
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_pd_lemma2.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): pure SU(2) rep theory lemma (no lattice)")
P("")
P("=== LEMMA: f_s=e^{s Re tr} on SU(2) ; c_j = (2/pi) int_0^pi f_s sin((2j+1)t) sin t dt ===")
P("    candidate closed form  c_j = (2(2j+1)/s) I_{2j+1}(s)")
P("")
th=np.linspace(0,np.pi,600001)
sinth=np.sin(th); f0=np.cos(th)
for s in (0.2,1.0,2.0,4.0,8.0,16.0):
    f=np.exp(s*np.cos(th))
    nf=f*sinth
    P("  s=%.1f"%s)
    worst=0.0
    for j in range(0,10):
        quadr=np.trapezoid(f*np.sin((2*j+1)*th)*sinth,th)*(2/np.pi)
        pred=(2*(2*j+1)/s)*iv(2*j+1,s)
        rel=abs(quadr-pred)/abs(pred) if pred>0 else 0.0
        worst=max(worst,rel)
    P("     worst rel across j=0..9 : %.3e"%worst)
    for j in (0,1,2,3):
        quadr=np.trapezoid(f*np.sin((2*j+1)*th)*sinth,th)*(2/np.pi)
        pred=(2*(2*j+1)/s)*iv(2*j+1,s)
        P("        j=%d quadr=%.12e formula=%.12e"%(j,quadr,pred))
    rec=np.zeros_like(th)
    for j in range(0,80):
        rec+=((2*(2*j+1)/s)*iv(2*j+1,s))*np.sin((2*j+1)*th)/np.where(sinth>0,sinth,1.0)
    P("     reconstruction max|sum_j c_j chi_j - f| (80 terms) = %.3e"%np.max(np.abs(rec-f)))
    P("")
P("=== positivity ===")
pos=True
for s in (0.02,0.05,0.1,0.5,1,2,4,8,16,32,64):
    for j in range(0,40):
        if (2*(2*j+1)/s)*iv(2*j+1,s) <= 0: pos=False
P("  all c_j > 0 for s>0, j<40 : %s"%pos)
P("")
P("=== conclusion ===")
P("  f_s = sum_j c_j chi_j with c_j>0  =>  f_s is a positive-definite class function on SU(2) for all s>=0.")
P("  Phi(D)=e^{beta sum_l Re tr D_l}=prod_l f_beta(D_l)  =>  pd on SU(2)^{N_L}.")
P("  kernel (U,V) -> Phi((gU g^{-1}) V^{-1}) is pd ; averaging over the gauge group preserves pd  =>  K>=0.")
OUT.close()
