import numpy as np
print("EST PEAK: 0.02 GB")
print("=== CORRECTED: does (I3f) exclude the trivial theory? ===")
print()
print("  units: sigma_lattice = a^2 * sigma_phys  =>  sqrt(sigma_lattice) = a * sqrt(sigma_phys)")
print("  trivial theory: m_phys = m_lattice/a -> +inf  =>  m_lattice = a^{1-p}, p in (0,1]")
print()
a=np.array([0.1,0.01,0.001,1e-4])
sp=1.0   # sigma_phys fixed
print("  %-8s %-14s %-26s %-24s"%("p","m_phys","m_lat/sqrt(sig_lat)","-> ?"))
for p in (0.0,0.25,0.5,0.75,1.0):
    mp=a**(1-p)/a            # m_phys
    ratio=a**(1-p)/(a*np.sqrt(sp))
    trend="-> 0" if p<0 else ("-> const" if p==0 else "-> inf")
    print("  %-8.2f %-14s %-26s %-24s"%(p,
        " ".join("%.3e"%v for v in mp)," ".join("%.3e"%v for v in ratio),trend))
print()
print("  => p=0   : m_phys = 1 (NOT trivial)          ; ratio -> const  (fine)")
print("  => p>0   : m_phys -> inf (TRIVIAL)           ; ratio -> inf    => C-prime = inf")
print()
print("  VERDICT: (I3f) with C-prime < inf EXCLUDES every p>0 case,")
print("           i.e. exactly the trivial theories.  [T]")
print()
print("  === and (I3f)'s OTHER side, C-prime > 0, excludes m_phys -> 0 (gapless) ===")
for p in (0.0,-0.5):
    ratio=a**(1-p)/(a*np.sqrt(sp))
    print("   p=%.1f : m_phys = a^{-p} = %s  ; ratio = %s"%(p,
        " ".join("%.2e"%v for v in a**(1-p)/a)," ".join("%.2e"%v for v in ratio)))
print("   => p<0 (gapless, m_phys->0) gives ratio -> 0 => C-prime = 0 => EXCLUDED by C-prime>0  [T]")
