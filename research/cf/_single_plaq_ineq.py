import numpy as np, io, sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_single_plaq_ineq.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
tr=getattr(np,'trapezoid',None) or getattr(np,'trapz')
P("dimcheck (CLAUDE.md 7.7): continuous SU(2) ; single plaquette = 1 gauge-invariant angle ; dimension-free")
P("  single plaquette: dmu ~ exp(-beta(1-cos th)) sin^2(th) dth , th in [0,pi]")
P("  q = cos th ; gradient ~ sin th ; E[H] = beta <cos th>")
P("  QUESTION: is  Var(sin th) <= beta <cos th>  ?")
P("")
th=np.linspace(0,np.pi,400001)
ss=np.sin(th)**2
P("%-8s %-14s %-14s %-14s %-14s %-10s"%("beta","<cos th>","Var(sin th)","beta<cos>","diff","sign"))
for beta in (1/48,0.05,0.1,0.5,1.0,1.5,2.0,2.5,3.0,4.0,6.0,8.0,20.0):
    w=np.exp(-beta*(1-np.cos(th)))*ss
    Z=tr(w,th)
    c=tr(w*np.cos(th),th)/Z
    sin_mean=tr(w*np.sin(th),th)/Z
    var=tr(w*np.sin(th)**2,th)/Z - sin_mean**2
    d=beta*c-var
    P("%-8.4f %-14.6e %-14.6e %-14.6e %-14.6e %-10s"%(beta,c,var,beta*c,d,"OK" if d>=0 else "VIOL"))
P("")
P("  if diff >= 0 for all beta => the single-plaquette inequality holds (leading comparison)")
P("  combined with Gershgorin (theta<1, CF376) => (star) reduces further")
