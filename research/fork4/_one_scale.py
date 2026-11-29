import numpy as np
print("EST PEAK: 0.02 GB")
print("="*78)
print("R181 (round 6): is every observable a PURE POWER of Lambda ?")
print("="*78)
print()
print("  [T] pure SU(2) Yang-Mills has exactly ONE dimensionful parameter:")
print("      g (or equivalently Lambda_QCD).  there is no other scale.")
print("  [T] therefore every observable O with mass dimension d satisfies")
print("         O = c * Lambda^d ,   c a PURE NUMBER (RG-invariant).")
print("  => m = c_1 Lambda ,  sigma = c_2 Lambda^2 , with c_1, c_2 pure numbers.")
print()
print("  [T] hence (I3f) is EQUIVALENT to:  c_1 is finite and nonzero.")
print("      c_1 = 0  => massless (no gap).   c_1 = inf => no continuum limit.")
print("  and 'c_1 finite nonzero' IS the mass gap statement.")
print()
print("  === this is the SAME statement in every variable ===")
cases=[
 ("m/?sigma -> C'", "c_1/sqrt(c_2) = C'", "value of the ratio"),
 ("c_m = c_sigma/2", "automatic", "rate, not value"),
 ("single scale", "c_1, c_2 pure numbers", "equivalent to the mass gap"),
 ("? > 0", "c_2 > 0", "equiv to c_1 > 0 (both = 'the theory is massive')"),
]
print("  %-22s %-24s %s"%("formulation","reduces to","note"))
for a,b,c in cases:
    print("  %-22s %-24s %s"%(a,b,c))
print()
print("  => every formulation the session has tried reduces to the SAME constant c_1.")
print("     there is no intermediate statement available by dimensional analysis alone.")
