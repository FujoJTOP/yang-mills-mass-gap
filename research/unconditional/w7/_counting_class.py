import numpy as np
print("EST PEAK: 0.02 GB")
print("=== is 'counting error' a distinct class? recount the six incidents ===")
print()
inc=[
 ("fork3 R76","dfact range(1,2*n+1,2) instead of range(1,4*n,2)","COUNTING (wrong upper bound)"),
 ("fork3 R72","truncation at 1/u instead of u^{-1/sig}","COUNTING (wrong index)"),
 ("fork3 R75","rate from the wrong bound","DERIVATION (used weaker bound)"),
 ("fork3 R65","(C2) => nontrivial","GENERALISATION (over-reach)"),
 ("fork2 R131","ratio<=1 => sum<=1/(1-u)","DERIVATION (invalid step)"),
 ("fork2 R143","sqrt(sigma_lat) = a^0.5 instead of a","COUNTING (wrong power)"),
]
from collections import Counter
c=Counter(x[2].split("(")[0].strip() for x in inc)
for k,v in c.most_common(): print("  %-16s %d"%(k,v))
print()
print("  => COUNTING is the largest single class (3 of 6).")
print()
print("  === why counting errors are special ===")
print("  they are SILENT: a wrong power/index still gives a well-typed expression,")
print("  often still 'looks right' dimensionally, and the limit is wrong by a factor a^k.")
print()
print("  demo: sigma_lat = a^2 sigma_phys  vs  the erroneous sigma_lat = a sigma_phys")
for a in (0.1,0.01,1e-3):
    ok  = a/(a*1.0)          # m_lat/sqrt(sigma_lat) with correct sqrt(sigma)=a
    bad = a/(a**0.5*1.0)     # with the wrong sqrt(sigma)=a^{0.5}
    print("   a=%-7.0e : correct=%.6e   wrong=%.6e   ratio=%.1f"%(a,ok,bad,ok/bad))
print("  => the wrong power makes a CONSTANT look like it BLOWS UP -> conclusion flips.")
print()
print("  === the cheap guard: always state the engineering dimension ===")
print("  m_lat has dim [mass]^1 ; sigma_lat has dim [mass]^2 => sqrt(sigma) has dim [mass]^1")
print("  => m/sqrt(sigma) is DIMENSIONLESS => in lattice units it must be a^0 * f(a*m_phys,...)")
print("  => any result with a nonzero net power of a is wrong.")
