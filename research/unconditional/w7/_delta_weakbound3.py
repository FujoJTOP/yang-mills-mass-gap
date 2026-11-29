# -*- coding: utf-8 -*-
"""fork3 R98 corrected: Delta = O(a^p) gives a^2 Delta = a^(2+p)."""
import numpy as np

print("EST PEAK: 0.02 GB")
print("=== corrected: if Delta = O(a^p) then a^2 Delta = O(a^(2+p)) ===")
print()
print("  %-12s %-8s %-22s %-14s" % ("Delta", "p", "a^(2+p) at a=1e-6", "a^2 Delta -> 0 ?"))
a = 1e-6
for lab, p in [("O(a^2)", 2.0), ("O(a)", 1.0), ("O(1)", 0.0),
               ("O(a^-1)", -1.0), ("O(a^-1.5)", -1.5), ("O(a^-2)", -2.0)]:
    v = a ** (2 + p)
    print("  %-12s %-8.1f %-22.6e %-14s" % (lab, p, v, "YES" if p > -2 else "NO"))
print()
print("  === with a log: Delta = O(a^p (ln)^k) ===")
for lab, p, k in [("O(ln)", 0.0, 1), ("O(a^-1 ln)", -1.0, 1),
                  ("O(a^-2 ln)", -2.0, 1), ("O(a^-2 (ln)^5)", -2.0, 5)]:
    v = a ** (2 + p) * (np.log(1 / a)) ** k
    print("  %-16s p=%-6.1f k=%-3d : a^2 Delta = %.6e   %s"
          % (lab, p, k, v, "ok" if v < 1e-3 else "FAILS"))
print()
print("  => sufficient: Delta = o(a^-2), logs allowed (they only shift the exponent)")
print("  => fork3 R98 is RIGHT; my 'O(a^2)' (Symanzik, p=2) was 2 orders too strong")
print("     (not 3: p=2 vs p=-2 differ by 4 orders in Delta, i.e. a^4 vs a^0 in the product)")
print()
print("  === honest accounting of how strong the requirement really is ===")
print("  the chain needs  Delta NOT grow like a^-2 or faster.")
print("  Symanzik (p=2)          -> a^4      very safe")
print("  mere boundedness (p=0)  -> a^2      still fine")
print("  any p > -2              -> -> 0     fine")
print("  p = -2 (or worse)       -> O(1)     FAILS")
print()
print("  VERDICT: (S1) target = [Phi bounded] + [Delta = o(a^-2)].  R98 accepted.")
print("           My round-164 'Symanzik O(a^2)' was one full power too strong.")
