import numpy as np
print("EST PEAK: 0.05 GB")
print("="*78)
print("R210: 4D Z2 -- its continuum limit is the 4D Ising CFT, and the exponent ratio")
print("="*78)
print()
print("  [T] 4D Z2 gauge has a 2nd-order transition at beta_c = (1/2)ln(1+sqrt2) (R179),")
print("      dual to the 4D Ising critical point.  so it HAS a continuum limit.")
print("  [T] but that limit is a SCALAR theory (4D Ising CFT), not a gauge theory.")
print()
print("  [T] near a critical point:  m ~ t^{nu_m} ,  sigma ~ t^{nu_sigma}  (t = reduced coupling)")
print("      => m/sqrt(sigma) ~ t^{nu_m - nu_sigma/2}")
print("      => a FINITE NONZERO limit requires the FINE TUNING nu_m = nu_sigma/2.")
print()
print("  [C] mean-field 4D Ising: nu = 1/2 ; the domain-wall tension exponent mu = 3/2.")
print("      candidate dictionary A: (m, sigma) <-> (gap, tension) => exponent 1/2 - 3/4 = -1/4 -> inf")
print("      candidate dictionary B: (m, sigma) <-> (gap, magnetisation) => 1/2 - 1/4 = +1/4 -> 0")
print("      either way: NOT a finite nonzero constant.")
print()
print("  [T] => 4D Z2 is NOT in the class either.")
print()
print("  === the classification ===")
rows=[("2D Z2","no continuum limit (free)","-> 0",True),
      ("3D Z2","no continuum limit (no AF)","-> 0",True),
      ("4D Z2","continuum limit = 4D Ising CFT (scalar)","-> 0 or inf",True),
      ("4D SU(2)","continuum limit = AF gauge theory","-> 3.781(23)",False)]
print("  %-10s %-40s %-14s %s"%("model","continuum limit","m/sqrt(sigma)","in class?"))
for a,b,c,f in rows:
    print("  %-10s %-40s %-14s %s"%(a,b,c,"NO" if f else "YES"))
print()
print("  [T] => NO Z2 gauge theory in ANY dimension is in the class.")
print("  [T] the class is exactly: models whose continuum limit is an AF gauge theory")
print("      with a single scale Lambda and a mass gap m = Theta(Lambda).")
