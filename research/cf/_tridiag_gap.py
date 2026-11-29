import numpy as np, io, sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_tridiag_gap.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): continuous SU(2) ; S^3 hyperspherical ; dimension-free")
P("  CORRECTED: the Poincare constant is 1/(lambda1-lambda0), NOT 1/lambda_min")
P("  (after the similarity transform f -> e^{gamma q0/2} f, the operator is -Delta+gamma cos th,")
P("   whose GROUND STATE is negative; the gap is lambda1-lambda0.)")
P("EST PEAK: ~0.2 GB")
from scipy.linalg import eigh_tridiagonal
P("")
P("%-9s %-13s %-13s %-13s %-13s"%("gamma","lam0","lam1","gap","c=1/gap"))
rows=[]
for gam in (0.0,1.0,2.5,5.0,10.0,20.0,40.0,80.0,160.0):
    n=int(120+10*np.sqrt(max(gam,0.0))+3*gam)
    l=np.arange(n)
    d=l*(l+2.0); e=np.full(n-1,gam/2.0)
    vals=eigh_tridiagonal(d,e,eigvals_only=True,select='i',select_range=(0,1))
    g=vals[1]-vals[0]
    P("%-9.2f %-13.6e %-13.6e %-13.6e %-13.6e"%(gam,vals[0],vals[1],g,1.0/g))
    rows.append((gam,g))
P("")
P("  check gamma=0: gap should be 3 (the first nonzero eigenvalue of -Delta_{S^3}) => c=1/3")
P("  asymptotics: cos th ~ 1-th^2/2 => harmonic oscillator => gap ~ sqrt(gamma) => c ~ 1/sqrt(gamma)")
P("")
P("  => c(gamma) DECREASES with gamma.  Then the Holley-Stroock e^{24 beta} is enormously loose,")
P("     and the C-2 rate m ~ 1/c actually GROWS with beta.")
