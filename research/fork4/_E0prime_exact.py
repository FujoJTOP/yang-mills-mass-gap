import numpy as np
from math import gamma, pi, factorial, log
print("EST PEAK: 0.01 GB")
print("=== exact C_D for the L1 bound:  int_{R^D}(1+|x|)^{-(D+1)} dx ===")
print("  = Omega_D * B(D,1) = (2 pi^{D/2}/Gamma(D/2)) * (1/D)")
print("  => C_{4n} = 2 pi^{2n} / (4n * Gamma(2n))     [my earlier 2pi^{2n}/Gamma(2n) overestimates by 4n]")
print()
print("%-4s %-20s %-20s %-20s %s"%("n","2pi^{2n}/Gamma(2n)","exact C_{4n}","sigma_n=(2C)^n","sigma_n/n!"))
best=0.0; bestn=0
for n in range(1,15):
    over = 2*pi**(2*n)/gamma(2*n)
    exact= 2*pi**(2*n)/(4*n*gamma(2*n))
    sig  = (2*exact)**n
    r    = sig/factorial(n)
    if r>best: best=r; bestn=n
    print("%-4d %-20.6e %-20.6e %-20.6e %.6e"%(n,over,exact,sig,r))
print()
print("  max of sigma_n/n! over n<=14 : %.6e at n=%d  (earlier rough estimate: 5485 at n=3)"%(best,bestn))
print("  => A = %.0f suffices (exact C_{4n} is SMALLER than my earlier estimate)"%np.ceil(best))
print()
print("=== also verify half-integer/odd-D formula consistency for D=4,8 (n=1,2) ===")
for D in (4,8):
    C=2*pi**(D/2)/(D*gamma(D/2))
    num=gamma(D)*gamma(1)/gamma(D+1)
    print("  D=%d : C_D=%.10f   Omega_D/D=%.10f   B(D,1)=1/D=%.10f"%((D if False else D),C,2*pi**(D/2)/gamma(D/2)/D,num))
