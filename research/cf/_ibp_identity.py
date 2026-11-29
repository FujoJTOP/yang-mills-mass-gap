import numpy as np, io, sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_ibp_identity.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
tr=getattr(np,'trapezoid',None) or getattr(np,'trapz')
P("dimcheck (CLAUDE.md 7.7): continuous SU(2) ; single class angle ; dimension-free")
P("  IBP identity:  E[d q] = beta Cov(dS,q) + Cov(Phi',q)      q=cos th, Phi'=-2cot th, d=d/dth")
P("  species (CF393): Cov(Phi',q) <= 0")
P("  check the auxiliary inequality |Cov(Phi',q)| <= <sin th>  (would give |Cov(dS,q)| <= 2/beta)")
P("")
th=np.linspace(0.001,np.pi-0.001,1200001); ss=np.sin(th)**2
P("%-8s %-13s %-13s %-13s %-13s %-12s"%("beta","<sin>","|Cov(Phi',q)|","ratio","|Cov(dS,q)|","2/beta"))
for beta in (0.0208,0.1,0.5,1.0,2.0,2.5,4.0,8.0,20.0):
    w=np.exp(-beta*(1-np.cos(th)))*ss
    Z=tr(w,th)
    q=np.cos(th); dq=-np.sin(th)
    cot=1.0/np.tan(th); dS=np.sin(th)   # dS/dth = sin th  (single plaquette, S=1-cos th)
    mq=tr(w*q,th)/Z
    mcot=tr(w*cot,th)/Z
    covP=tr(w*q*cot,th)/Z-mq*mcot
    mdS=tr(w*dS,th)/Z
    covdS=tr(w*q*dS,th)/Z-mq*mdS
    ms=tr(w*np.sin(th),th)/Z
    Edq=tr(w*dq,th)/Z
    lhs=Edq; rhs=beta*covdS+covP
    P("%-8.4f %-13.6e %-13.6e %-13.6f %-13.6e %-12.4f"%(beta,ms,abs(covP),abs(covP)/ms,abs(covdS),2.0/beta))
    if abs(lhs-rhs)>1e-8*max(1,abs(lhs)):
        P("   IBP CHECK FAIL: lhs=%.8e rhs=%.8e"%(lhs,rhs))
P("")
P("  identity check printed only on failure; no failure line => identity holds to 1e-8.")
P("  if ratio <= 1 for all beta => |Cov(Phi',q)| <= <sin> => |Cov(dS,q)| <= 2/beta")
