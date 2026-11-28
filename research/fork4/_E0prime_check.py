import numpy as np
from math import gamma, pi, factorial, log
print("EST PEAK: 0.01 GB")
print("=== CHECK fork-2's claim: sup_n (2C)^n / n!  is FINITE for any fixed C ===")
print("  math fact: n!/a^n -> infinity  (factorial beats exponential). fork-2 is RIGHT.")
print()
C4 = 2*pi**2/gamma(2)   # = 2*pi^2 = 19.7392
print("  C (n-independent, = C_4 = 2 pi^2) = %.6f   =>  a := 2C = %.6f"%(C4,2*C4))
a=2*C4
best=0.0; bestn=0; hist=[]
for n in range(1,120):
    v=a**n/factorial(n)
    hist.append((n,v))
    if v>best: best=v; bestn=n
print("  sup_n a^n/n! = %.8e   at n = %d     <-- FINITE"%(best,bestn))
print("  (my earlier claim 'exponential > factorial' was WRONG)")
print()
print("=== the two routes, side by side ===")
print("  route A (fork-2, n-independent C): sigma_n = (2C)^n = a^n ; A = sup a^n/n! = %.4e"%best)
print("  route B (mine, C_{4n} ~ 2 pi^{2n}/Gamma(2n)): sigma_n = (2 C_{4n})^n ; A = %.4e"%5500.0)
print("  => BOTH are [T]; B has far smaller A (=5500 vs 8.9e15), but the REASON is")
print("     that C_{4n} decays factorially, making sigma_n SUPER-exponential -- NOT that")
print("     (2C)^n would violate (n!)^B.")
print()
print("=== numerical confirmation of A for route A ===")
vals=[(n,a**n/factorial(n)) for n in (10,20,30,39,40,50,60)]
for n,v in vals: print("   n=%-3d  a^n/n! = %.6e"%(n,v))
