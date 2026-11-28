import numpy as np
from math import gamma, pi, factorial
print("EST PEAK: 0.01 GB")
print("=== fork-2's claim: with corrected C_4=4.934802, their route gives A ~ 33 ? ===")
C4_exact = 2*pi**2/(4*gamma(2))   # = 2 pi^2 / 4 = pi^2/2
print("  exact C_4 = 2pi^2/(4*Gamma(2)) = pi^2/2 = %.10f"%C4_exact)
a = 2*C4_exact
best=0.0; bestn=0
for n in range(1,80):
    v=a**n/factorial(n)
    if v>best: best=v; bestn=n
print("  route A (fork-2, FIXED C): sigma_n=(2C)^n=a^n with a=%.6f"%a)
print("     sup_n a^n/n! = %.6e  at n=%d"%(best,bestn))
print("     asymptotic e^a/sqrt(2 pi a) = %.6e"%(np.exp(a)/np.sqrt(2*pi*a)))
print()
print("  route B (mine, C_{4n} DECAYS): sigma_n=(2 C_{4n})^n")
bestB=0.0; bestBn=0
for n in range(1,20):
    Cn = 2*pi**(2*n)/(4*n*gamma(2*n))
    v = (2*Cn)**n/factorial(n)
    if v>bestB: bestB=v; bestBn=n
print("     sup_n sigma_n/n! = %.6e  at n=%d"%(bestB,bestBn))
print()
print("=== CONCLUSION ===")
print("  fork-2's claim 'with corrected C_4 their route also gives A~33' is FALSE:")
print("  their route with C_4=pi^2/2 gives A = %.0f (not 33)."%np.ceil(best))
print("  the reason A is small in MY route is that C_{4n} DECAYS factorially with n")
print("  (sigma_n super-exponential); a FIXED C always gives A ~ e^{2C}/sqrt(4 pi C) > 1.")
print()
print("  both valid; A: mine 33, fork-2 (corrected C_4) %.0f, fork-2 (old C_4) 8.88e15"%np.ceil(best))
