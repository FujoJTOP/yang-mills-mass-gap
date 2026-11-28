import numpy as np
print("EST PEAK: 0.01 GB")
print("=== the ORDER of limits in (I3f): L -> inf FIRST, then a -> 0 ===")
print()
print("  toy model: m(a,L) = a + 1/L   (a mass gap that is a + finite-size correction)")
print("  %-10s %-16s %-16s %s"%("step","value","ratio to a","note"))
print("  correct order:  m(a) = lim_L m(a,L) = a  ;  m(a)/a = 1  ->  C = 1")
for a in (1e-1,1e-2,1e-3):
    mLim=a                      # lim_L
    print("  %-10.0e %-16.6e %-16.6f %s"%(a,mLim,mLim/a,"a + lim_L 1/L = a"))
print()
print("  WRONG order: lim_a m(a,L) = lim_a (a + 1/L) = 1/L ; then L->inf gives 0")
for L in (10,100,1000):
    print("  L=%-8d lim_a m(a,L) = 1/L = %.6e -> (L->inf) 0"%(L,1.0/L))
print()
print("  => lim_{a->0} lim_{L->inf} = 1  but  lim_{L->inf} lim_{a->0} = 0   => NOT commutative")
print()
print("=== ratio form is safe under the correct order ===")
print("  if m(a,L)->m(a), sigma(a,L)->sigma(a)>0 as L->inf, then (m/sqrt sigma)(a,L) -> m(a)/sqrt(sigma(a))")
for a in (1e-2,1e-3):
    for L in (100,1000,10000):
        m_=a+1.0/L; s_=a*a*(1+1.0/L)   # sigma_phys fixed, sigma_lattice = a^2 sigma_phys
        val=m_/np.sqrt(s_)
        if L==10000: print("  a=%-8.0e L=%-6d  m/sqrt(sigma) = %.10f  -> limit = %.10f"%(a,L,val,a/a))
print()
print("  => ratio-of-limits equals limit-of-ratios here; the ORDER matters only for the outer limit.")
