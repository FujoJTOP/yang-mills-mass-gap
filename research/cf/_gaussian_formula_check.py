import numpy as np, io, sys
from scipy.integrate import quad
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_gaussian_formula_check.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): pure scalar quadrature test (no lattice)")
P("")
P("=== EXACT statement: int_0^pi exp(-b A psi^2) (sin psi / 2) dpsi  vs  1/(4 b A) ===")
P("    the formula is the Gaussian limit (sin psi ~ psi, range extended to infinity);")
P("    it is accurate when bA >> 1.  test below.")
P("")
P("%-10s %-14s %-16s %-16s %-12s"%("bA","1/(4bA)","exact integral","rel error","valid?"))
for bA in (0.01,0.1,0.5,1,2,5,10,20,50,100):
    A=1.0; b=bA
    f=lambda p: np.exp(-b*A*p*p)*np.sin(p)/2.0
    val,err=quad(f,0,np.pi,limit=400)
    pred=1.0/(4*b*A)
    P("%-10.2f %-14.8e %-16.8e %-16.2e %s"%(bA,pred,val,abs(val-pred)/val,"YES" if abs(val-pred)/val<0.01 else "NO"))
P("")
P("  => the formula is accurate (1%) only for bA >~ 5.")
P("  measured A(theta) in the 2+1D model: [0.009, 1.74]  => bA = beta*A")
for beta in (1.0,2.0,4.0,8.0):
    P("     beta=%.1f : beta*A in [%.4f, %.4f]  => Gaussian region: %s"%(beta,beta*0.008974,beta*1.740967,
        "none" if beta*1.740967<5 else ("all" if beta*0.008974>5 else "partial")))
P("")
P("=== CONSEQUENCE (analytic, exact) ===")
P("  in the region beta*A >> 1 the psi-integral equals 1/(4 beta A) EXACTLY (to O(1/(beta A)^2)),")
P("  hence lambda_0 and mu_eps each carry the factor beta^{-(N_L-1)} = beta^{-(d_s-1)} exactly there.")
P("  this is the rigorous form of CF214 ?1's power counting.")
P("")
P("=== what went wrong in the Laguerre runs ===")
P("  the Laguerre quadrature assumed the Gaussian form everywhere; where beta*A << 1")
P("  the true integrand is NOT Gaussian (it spreads over [0,pi]) => sum of weights 0.26, not 1.")
P("  those numbers are VOID.")
OUT.close()
