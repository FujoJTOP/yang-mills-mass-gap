# -*- coding: utf-8 -*-
"""fork3 R98: the requirement on Delta is o(a^-2), not O(a^2)."""
import numpy as np

print("EST PEAK: 0.02 GB")
print("=== fork3 R98: requirement on Delta is o(a^-2), not O(a^2) ===")
print()

a = 1e-6
print("  a^2 c_dyn = a^2 Phi(g(a)) + a^2 Delta(a)")
print("  term 1: <= C a^2 -> 0   (given Phi bounded)")
print("  term 2: a^2 Delta -> 0  <=>  Delta = o(a^-2)")
print()
print("  %-14s %-22s %-10s" % ("Delta scales as", "a^2 Delta (a=1e-6)", "sufficient?"))
cases = [
    ("O(a^2)",       a * a * a ** (-2.0), True),
    ("O(1)",         a * a * 1.0,         True),
    ("O(ln)",        a * a * np.log(1 / a), True),
    ("O(a^-1)",      a * a * a ** (-1.0), True),
    ("O(a^-2)",      a * a * a ** (-2.0), False),
    ("O(a^-2 ln)",   a * a * a ** (-2.0) * np.log(1 / a), False),
]
for lab, v, ok in cases:
    print("  %-14s %-22.6e %-10s" % (lab, v, "ok" if ok else "FAILS"))
print()
print("  => sufficient iff the growth exponent < 2 (with logs controlled).")
print("  => my 'O(a^2)' (Symanzik) was 3 orders too strong.  fork3 R98 accepted.")
print()
print("  === a^2 Delta -> 0 for Delta = O(1) across a-range ===")
print("  %-12s %-18s %-18s" % ("a", "a^2 (Delta=1)", "a^2 ln(1/a)"))
for aa in (1e-2, 1e-4, 1e-6, 1e-10, 1e-20):
    print("  %-12.0e %-18.6e %-18.6e" % (aa, aa * aa, aa * aa * np.log(1 / aa)))
print()
print("  VERDICT: (S1) target = [Phi bounded] + [Delta = o(a^-2)].")
print("           Symanzik O(a^2) is overkill; O(1) and O(ln) both suffice.")
