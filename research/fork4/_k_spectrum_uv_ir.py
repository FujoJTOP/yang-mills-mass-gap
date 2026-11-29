import numpy as np
from scipy.special import iv
print("EST PEAK: 0.01 GB")
print("="*78)
print("R111 (53rd line): K's spectrum via character expansion -- UV gap vs IR gap")
print("="*78)
print()
print("  single-link kernel: kappa(g,g') = exp(beta_t c(g,g')) , c = tr(g^dag g')/2")
print("  it is a CLASS FUNCTION of g^dag g' => diagonalized by Peter-Weyl:")
print("     kappa = sum_j (2j+1) t_j chi_j ,   t_j = I_{2j+1}(beta_t)/I_1(beta_t)  (SU(2))")
print("  => K = kappa^{tensor N} has spectrum { prod_l t_{j_l} } , largest t_0 = 1.")
print()
print("  %-10s %-12s %-12s %-14s %-14s"%("beta_t","I_1","I_2","t_1/2=I_2/I_1","1-t_1/2"))
for b in (2.0,5.0,10.0,50.0):
    i1=iv(1,b); i2=iv(2,b); t=i2/i1
    print("  %-10.1f %-12.6e %-12.6e %-14.8f %-14.8f"%(b,i1,i2,t,1-t))
print()
print("  asymptotics: 1 - t_{1/2} = 3/(2 beta_t) + O(1/beta^2)   [power law]")
for b in (10.0,50.0,200.0):
    print("    beta=%-6.1f : 1-t = %.6e ; 3/(2 beta) = %.6e ; ratio = %.6f"%(b,1-iv(2,b)/iv(1,b),1.5/b,(1-iv(2,b)/iv(1,b))/(1.5/b)))
print()
print("=== the key separation ===")
print("  K's gap (UV):      1 - t_{1/2} = O(1/beta)        -> POWER LAW, order 1/beta")
print("  T's gap (IR):      m = Theta(a) = exp(-c_req beta) -> EXPONENTIAL, astronomically small")
b0=11*2/(48*np.pi**2); creq=1/(8*b0)
for b in (2.0,5.0,10.0):
    print("    beta=%-5.1f : K-gap ~ %.3e   ;   m ~ %.3e   ;   ratio %.3e"%(b,1.5/b,np.exp(-creq*b),(1.5/b)/np.exp(-creq*b)))
print()
print("  => the two gaps are separated by astronomically many orders.")
print("  => K's spectrum (a UV object) gives NO handle on m (an IR object).")
print("  => the IR gap is produced by M_f, NOT by K.   [NG] for the 53rd line.")
