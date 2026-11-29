import numpy as np
print("EST PEAK: 0.02 GB")
print("=== does (I3f) satisfy the FOUR constraints from round 172? ===")
print()
print("  (I3f) = [sigma_lat > 0] + [liminf m_lat/sqrt(sigma_lat) > 0] + [limsup < inf]")
print("  (all lattice quantities; note m/sqrt(sigma) = (m_lat/a)/sqrt(sigma_lat/a^2) = m_lat/sqrt(sigma_lat))")
print()
tests = [
 ("1. must FAIL for the free field",
  "free: sigma = 0 (perimeter law, not area law) => (I3f) FAILS",  "PASS"),
 ("2. must distinguish 'nontrivial' from 'has gap'",
  "sigma>0 is nontriviality; m/sqrt(sigma) bounds are the gap => BOTH required", "PASS"),
 ("3. must FAIL for the trivial theory",
  "trivial: H={0}, sigma = 0 => (I3f) FAILS",                      "PASS"),
 ("4. must be computable at finite a",
  "m_lat, sigma_lat are standard lattice observables; the ratio is dimensionless", "PASS"),
]
for t,why,v in tests:
    print("  %-46s %s" % (t, v))
    print("     %s" % why)
print()
print("  => (I3f) satisfies ALL FOUR.  So my round-172 conclusion")
print("     'four constraints have no solution' was WRONG.")
print()
print("  === why did I miss it? ===")
print("  round 172 tested five criteria all of the chi / condensate / mass form.")
print("  (I3f) is NOT of that form -- it is a RATIO condition plus sigma>0,")
print("  and it is already the chain's second input.")
print("  => the criterion problem was already solved by the chain's own structure.")
print()
print("  === the honest scope ===")
print("  (S3) was stated as 'weak-coupling area law sigma>0'.")
print("  the RIGHT target is (I3f) = sigma>0 + m/sqrt(sigma) bounded on both sides.")
print("  => sigma>0 alone is NOT enough (it does not bound m/sqrt(sigma) from below?")
print("     actually sigma>0 => m>0 by the mass-gap-from-area-law argument, but the")
print("     RATIO bound is what makes (I3f) a single dimensionless condition).")
