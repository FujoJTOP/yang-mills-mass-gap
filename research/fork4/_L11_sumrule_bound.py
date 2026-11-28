import numpy as np
print("EST PEAK: 0.01 GB")
# L11: combine  chi_L <= (2/m) Var(q)   with the [T] sum rule  int_0^inf chi_L dbeta = 1
#      =>  int Var(q)/m dbeta >= 1/2
#      with GAP-2  m = C' sqrt(sigma_lattice)  =>  C' <= 2 int Var(q)/sqrt(sigma) dbeta
print("=== step 1: verify  sum_{t in Z} e^{-s|t|} = coth(s/2) <= 2/s  for s <= 2 ===")
ok=True
for s in np.linspace(0.01,2.0,2000):
    lhs=(1+np.exp(-s))/(1-np.exp(-s))
    if lhs > 2/s + 1e-12: ok=False; print("  violation at s=%.4f: %.10f > %.10f"%(s,lhs,2/s)); break
print("  coth(s/2) <= 2/s on s in (0,2]: ", ok)
print()
print("=== step 2: with m <= 2, sum_{x} sum_t Gamma <= (2/m) sum_x Gamma(0,x) = (2/m) Var(q) ===")
print("  (since s >= m and coth decreasing, coth(s/2) <= coth(m/2) <= 2/m)")
ok2=True
for m in np.linspace(0.01,2.0,2000):
    for s in np.linspace(m,5.0,200):
        if (1+np.exp(-s))/(1-np.exp(-s)) > 2/m + 1e-12: ok2=False; break
    if not ok2: break
print("  coth(s/2) <= 2/m for all s>=m, m<=2:", ok2)
print()
print("=== step 3: consequence given GAP-2 (m = C' sqrt(sigma_lattice)) ===")
print("  1 = int chi_L dbeta <= int (2/m) Var(q) dbeta = (2/C') int Var(q)/sqrt(sigma) dbeta")
print("  =>  C' <= 2 * int_0^inf Var(q_beta)/sqrt(sigma_lattice(beta)) dbeta")
print()
print("=== numerical sanity: pick a model and check the inequality direction ===")
# toy: Var(q) = (a L)^8 with a=e^{-c beta}, sigma_lattice = sigma_phys a^2
b0=11*2/(3*(4*np.pi)**2); c=1/(8*b0)
print("  b0=%.10f  c=1/(8b0)=%.10f"%(b0,c))
for Cprime in (1.0,3.0,10.0):
    # integrate Var/sqrt(sigma) = (a^8)/(a) = a^7   (in lattice units, with Lambda_phys=1 scale)
    betas=np.linspace(0,60,200000); db=betas[1]-betas[0]
    a=np.exp(-c*betas)
    integ=np.sum(a**7)*db
    print("  C'=%-6.1f  int Var/sqrt(sigma) dbeta = %.6f   bound 2*int = %.6f   C' <= bound ? %s"%(Cprime,integ,2*integ,Cprime<=2*integ))
print()
print("=> L11 gives an UPPER bound on C' (not a lower bound). Consistent with R3/L3 direction.")
