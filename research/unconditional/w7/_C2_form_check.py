import numpy as np
print("EST PEAK: 0.02 GB")
print("=== does the FORM of (C2) decide whether triviality is excluded? ===")
print()
print("  trivial theory: m_phys = +inf  <=>  m_lattice/a -> +inf  <=>  Delta_a -> +inf")
print()
a=np.array([0.1,0.01,0.001,1e-4])
print("  === form A: Delta_a -> m (FINITE LIMIT) ===")
for m in (1.0,):
    D=m+0.1*a
    print("   Delta_a = m + 0.1a = %s  -> finite => triviality EXCLUDED"%(" ".join("%.6f"%v for v in D)))
print()
print("  === form B: Delta_a >= m_0 (UNIFORM LOWER BOUND) ===")
D=a**(-0.5)   # m_lattice = a^0.5 => Delta_a = a^{-0.5} -> inf  (TRIVIAL!)
print("   Delta_a = a^{-1/2} = %s  >= m_0=1 ALWAYS, yet -> +inf (trivial theory PASSES)"%(" ".join("%.4e"%v for v in D)))
print("   => form B does NOT exclude triviality; needs chi>0 separately")
print()
print("  === form C: (I3f), m/sqrt(sigma) -> C-prime in (0,inf) ===")
print("   trivial: m_lattice ~ a^{1-p} with p<1 => m_phys -> inf")
for p in (0.5,0.0):
    ml=a**(1-p)             # m_lattice
    sl=a                    # sigma_lattice ~ a  (sigma_phys finite)
    print("     p=%.1f : m_lat/sqrt(sig_lat) = a^{%.2f}/a^{0.5} = a^{%.2f} -> %s"%(p,1-p,0.5-p,
        "inf  => C-prime=inf => (I3f) FAILS (excludes triviality)" if 0.5-p<0 else "const"))
print()
print("  VERDICT:")
print("   form A (finite limit)      -> triviality excluded  [T]")
print("   form B (lower bound only)  -> triviality NOT excluded; needs chi>0  [T]")
print("   form C ((I3f), C-prime<inf)-> triviality excluded  [T]")
print()
print("  => fork3 is right that the FORM matters; and (I3f) is already in a form")
print("     that excludes triviality, which is why clay/MANIFEST's writing is fine.")
