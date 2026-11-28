import numpy as np
print("EST PEAK: 0.01 GB")
print("=== three regimes of rho(T_a) near 1, and the ratio (1-rho)/a ===")
print("model: 1-rho = C * a^s   ==>  (1-rho)/a = C * a^(s-1)")
print("%-10s %-14s %-16s %s"%("s","1-rho","(1-rho)/a limit","verdict"))
for s in (2.0,1.0,0.5):
    if s>1: v="0  (gapless)"
    elif s<1: v="infinity (TRIVIAL)"
    else: v="C in (0,inf)  (CLAY)"
    print("%-10.1f %-14s %-16s %s"%(s,"C a^%.0f"%s,"C a^%+.0f"%(s-1),v))
print()
print("=== fork-2 branch (A): m=beta(v1-v2) -> rho=exp(-m) -> 0 ===")
b=2.0; d=0.5
for beta in (2,4,6,8):
    m=beta*d; rho=np.exp(-m); a=np.exp(-beta*2.6917102912)
    print("  beta=%-2d m=%.3e rho=%.3e  rho<1? %s  (1-rho)/a=%.3e"%(beta,m,rho,rho<1,(1-rho)/a))
print("  => rho<1 holds, but (1-rho)/a -> infinity  => TRIVIAL, not Clay")
print()
print("=== fork-2 branch (B): m=c/beta -> rho->1 ===")
c=5.08804409
for beta in (2,4,6,8):
    m=c/beta; rho=np.exp(-m); a=np.exp(-beta*2.6917102912)
    print("  beta=%-2d m=%.3e rho=%.12f  rho<1? %s  (1-rho)/a=%.3e"%(beta,m,rho,rho<1,(1-rho)/a))
print("  => rho<1 holds (approaches 1), but (1-rho)/a -> infinity => TRIVIAL")
print()
print("=== Clay target: 1-rho = C*a ===")
C=1.0
for beta in (2,4,6,8):
    a=np.exp(-beta*2.6917102912); rho=1-C*a
    print("  beta=%-2d a=%.3e rho=%.12f  (1-rho)/a=%.6f"%(beta,a,rho,(1-rho)/a))
print("  => ratio = C exactly (finite nonzero) => CLAY")
print()
print("CONCLUSION: rho<1 alone does NOT separate the three cases;")
print("            the ratio (1-rho)/a is what separates them.")
