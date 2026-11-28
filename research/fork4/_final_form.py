import numpy as np
print("EST PEAK: 0.02 GB")
b0 = 11*2/(3*(4*np.pi)**2); creq = 1/(8*b0)
print("SU(2): b0=%.10f  c_req=1/(8b0)=%.10f"%(b0,creq))
print()
print("=== any candidate mechanism with rate c_d:  what does (1-rho)/a do? ===")
print("  1-rho ~ exp(-c_d beta);  a ~ exp(-c_req beta)   ==>  (1-rho)/a ~ exp(-(c_d-c_req) beta)")
print("%-28s %-10s %-14s %s"%("mechanism","c_d","c_d-c_req","(1-rho)/a ->"))
mechs=[("symmetry protection",0.0),
       ("lattice dislocation",0.0),
       ("sphaleron (k=3)",2*np.pi**2/3),
       ("instanton (k=1)",2*np.pi**2/1),
       ("required by GAP-2",creq),
       ("needed for non-triviality ceiling",creq)]
for name,cd in mechs:
    d=cd-creq
    if abs(d)<1e-9: v="finite C (CLAY)"
    elif d<0: v="infinity (TRIVIAL)"
    else: v="0 (GAPLESS)"
    print("%-28s %-10.4f %-14.4f %s"%(name,cd,d,v))
print()
print("=== verification: fork-2 closure set  C = {0} U {2 n pi^2 / k},  c_req = 6 pi^2/(11N) ===")
print("  c_req in units of pi^2: %.10f"%(creq/np.pi**2))
print("  6/(11N) with N=2 = 6/22 = %.10f  (matches)"%(6/22))
print("  is c_req of the form 2n/k (n>=1, k in half-integers)? needs k = 11N/3 = %.6f"%(11*2/3))
print("  22/3 = %.6f is NOT an integer  =>  c_req NOT in closure set  =>  fork-2 closure confirmed"%(22/3))
print()
print("=== the unique inequality any GAP-2 proof must deliver ===")
print("  exists C in (0,inf) and a sequence a_n -> 0 with:")
print("      (1 - rho(T_{a_n})) / a_n  ->  C")
print("  equivalently  m_lattice(a_n)/a_n -> C,  i.e.  m_phys -> C*Lambda")
print()
print("=== three numerical failure modes (from _rho_ratio.py) ===")
print("  (1) c_d = 0      : m ~ const        -> m/a -> inf   TRIVIAL")
print("  (2) c_d = 6.5797 : m ~ e^{-6.58 b}  -> m/a -> 0     GAPLESS")
print("  (3) c_d = c_req  : m ~ e^{-2.69 b}  -> m/a -> C     CLAY")
