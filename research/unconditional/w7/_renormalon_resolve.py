# -*- coding: utf-8 -*-
"""Is (G)'s n! the RESUMMED form of the unresummed (ln)^n ?"""
import numpy as np

print("EST PEAK: 0.02 GB")
print("=== is (G)'s n! the RESUMMED form of the unresummed (ln)^n ? ===")
print()

b0 = 0.046438875836
print("  b0 = %.12f" % b0)
print()
print("  UNRESUMMED (k=n): c_n g^{2n} ~ (2K/b0)^n (n!)^sigma ; K=1/pi^2 -> 2K/b0 = %.4f"
      % (2 / np.pi**2 / b0))
print("  RESUMED:          c_n ~ n! b0^n (standard renormalon) => K = b0")
print("     => c_n g^{2n} ~ n! (b0 g^2)^n = n! (2/L)^n     [b0 g^2 = 2/L]")
print()
print("  === optimal truncation of sum n! (2/L)^n ===")
print("  term ratio (n+1)(2/L) = 1 at n_* = L/2 - 1")
print("  => min term ~ exp(-n_*) ; error ~ exp(-L/2) => a^2 * error = a^{2.5} -> 0  [T]")
print()
print("  %-10s %-10s %-14s %-18s" % ("a", "L", "n_*=L/2-1", "min term~exp(-n_*)"))
for a in (0.1, 0.01, 1e-3, 1e-4):
    L = np.log(1 / a)
    ns = L / 2 - 1
    print("  %-10.0e %-10.3f %-14.2f %.6e" % (a, L, ns, np.exp(-ns)))
print()
print("  => resummed version: optimal truncation error ~ exp(-L/2) = a^{1/2}")
print("     => a^2 c_dyn ~ a^2 * a^{1/2} = a^{5/2} -> 0   [T]")
print()
print("  === does n! b0^n satisfy (G) with sigma=1 ? ===")
print("   |c_n| <= K^n n! with K = b0: exact equality => YES, sigma=1, K=b0")
print("   R84's K = 1/pi^2 = %.4f > b0 = %.4f => R84's bound is CONSISTENT (looser)"
      % (1 / np.pi**2, b0))
print()
print("  === the punchline ===")
print("  the (ln)^n of the unresummed series and the n! of the resummed one are the SAME object:")
print("  the n-fold scale integral turns (ln)^n/n! -type factors into n!.")
print("  => (G) is well-posed for the RESUMED coefficients;")
print("     the unresummed lattice coefficients are NOT the c_n of (G).")
print()
print("  === and this settles k:  k is not a free parameter ===")
print("  with resummation the logs are absorbed; without it they are not, and (G) is not")
print("  even the right statement.  So the question 'k=1 or k=n' is moot for the chain:")
print("  the chain needs the resummed coefficients.")
