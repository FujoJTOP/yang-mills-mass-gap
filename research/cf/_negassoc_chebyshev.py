import numpy as np, io, sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_negassoc_chebyshev.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
tr=getattr(np,'trapezoid',None) or getattr(np,'trapz')
P("dimcheck (CLAUDE.md 7.7): continuous SU(2) ; single plaquette = 1 class angle ; dimension-free")
P("  THEOREM (Chebyshev): cos(th) and cot(th) are BOTH strictly decreasing on (0,pi)")
P("  => Cov_mu(cos th, cot th) >= 0  for ANY positive density")
P("  => Cov_mu(q, Phi') = Cov(cos, -2cot) = -2 Cov(cos,cot) <= 0")
P("  test it numerically for the Wilson measure exp(-beta(1-cos th)) sin^2 th d th")
P("")
th=np.linspace(0.0015,np.pi-0.0015,800001)
ss=np.sin(th)**2
P("%-8s %-14s %-14s %-14s %-12s"%("beta","Cov(cos,cot)","Cov(q,Phi')","<q>","sign"))
for beta in (0.0208,0.1,0.5,1.0,2.0,2.5,4.0,8.0,20.0):
    w=np.exp(-beta*(1-np.cos(th)))*ss
    Z=tr(w,th)
    c=tr(w*np.cos(th),th)/Z
    cot=tr(w/np.tan(th),th)/Z
    cc=tr(w*np.cos(th)/np.tan(th),th)/Z
    cov_cc=cc-c*cot
    cov_qp=cov_cc*(-2.0)
    P("%-8.4f %-14.6e %-14.6e %-14.6e %-12s"%(beta,cov_cc,cov_qp,c,"NEG-OK" if cov_qp<=0 else "POS-BAD"))
P("")
P("  compare CF374/C8: their pair was (sin rho, -2 cot rho) -- sin is NOT monotone,")
P("  so Chebyshev does not apply and its sign is free.  C8 found Cov>0 there.")
P("  the CORRECT pair for the association is (q, Phi') = (cos th, -2 cot th) => NEGATIVE.")
P("")
P("  ALSO: check the marginal density f(q) is increasing (that is what the lattice needs):")
P("  dmu/dth = exp(-beta(1-cos th)) sin^2 th ; density in q=cos th is exp(-beta(1-q)) sqrt(1-q^2)")
P("  => increasing in q for every beta>0 (need derivative >=0)")
for beta in (1.0,2.5):
    q=np.linspace(-0.999,0.999,20001)
    f=np.exp(-beta*(1-q))*np.sqrt(1-q*q)
    df=np.gradient(f,q)
    P("    beta=%.1f : min df/dq = %.4e  (>=0 ? %s)"%(beta,df.min(),"YES" if df.min()>=-1e-9 else "NO"))
