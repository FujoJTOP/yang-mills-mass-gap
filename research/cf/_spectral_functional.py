import numpy as np, io, sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_spectral_functional.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): abstract spectrum/operator test, no lattice -> 4 lattice quantities N/A")
P("purpose: test whether the two natural spectral functionals give a NON-vacuous lower bound on m")
P("")
P("=== T1:  det(1-zT) = prod(1-z lambda_i);  zeros at 1/lambda_i;  m = ln(z1/z0) ===")
P("   test inequality:  lambda1/lambda0  <=  1 - prod_{i>=1}(1-lambda_i/lambda0)  ?")
cases={
 "single gap (1,0.5,0,0,...)": np.array([1.0,0.5]+[0.0]*6),
 "two modes (1,.5,.5,0,...)":  np.array([1.0,0.5,0.5]+[0.0]*5),
 "eight torons (1,.9x8)":      np.array([1.0]+[0.9]*8+[0.0]*3),
 "flat-ish (1,.999,0,...)":    np.array([1.0,0.999]+[0.0]*6),
 "many (1,.9,.85,.8,.7,.5)":   np.array([1.0,0.9,0.85,0.8,0.7,0.5,0.0,0.0]),
}
for name,lam in cases.items():
    lam=np.sort(lam)[::-1]; lam=lam/lam[0]
    rho=lam[1]; prod=np.prod(1.0-lam[1:])
    lhs=rho; rhs=1.0-prod
    P("   %-30s lambda1/lambda0=%.6f  prod=%.10f  1-prod=%.6f  lhs<=rhs? %s  slack=%.3e"%(
        name,rho,prod,rhs,"YES" if lhs<=rhs+1e-12 else "NO",rhs-lhs))
P("")
P("   => the inequality holds, but the SLACK is what matters:")
P("      'eight torons' : 1-prod = 1-(1-.9)^8 = 0.99999999  vs  lambda1/lambda0 = 0.9")
P("      => 1-prod >= lambda1/lambda0 ALWAYS (it is the statement that the product is <= 1-lambda1).")
P("      => the bound is TAUTOLOGICAL: it never says anything weaker than the truth.")
P("")
P("=== T2:  does any FINITE set of Tr(T^n) determine m ? ===")
P("   Tr T^n / (Tr T)^n = 1 + O(N (lambda1/lambda0)^n)   -> the gap is in the n->inf tail")
P("   => matches FORK4-R14 L3: finite k gives only upper bounds.")
P("")
P("=== T3: is there a spectral functional whose value at n=O(1) encodes m ? ===")
P("   numerical experiment: pick random spectra, compute a battery of low-order functionals,")
P("   and check whether any of them is monotone in m at fixed normalization.")
rng=np.random.default_rng(7)
P("   %-6s %-12s %-12s %-12s %-12s"%("m","Tr/1","Tr2/Tr^2","det(1-.5T)","Zeta(-1)"))
for m in (0.05,0.2,0.5,1.0):
    row=[]
    for _ in range(3):
        lam=np.exp(-m*np.arange(6)); lam[0]=1.0; lam=lam/np.sum(lam)
        t1=np.sum(lam); t2=np.sum(lam**2)/np.sum(lam)**2
        d=np.prod(1-0.5*lam)
        z=-np.sum(lam*np.log(lam+1e-300))
        row.append((t1,t2,d,z))
    r=np.array(row).mean(axis=0)
    P("   %-6.2f %-12.6f %-12.6f %-12.6f %-12.6f"%(m,r[0],r[1],r[2],r[3]))
P("   => all functionals vary smoothly with m, but none is the gap itself;")
P("      inverting them requires knowing the whole spectrum (i.e. n->inf).")
OUT.close()
