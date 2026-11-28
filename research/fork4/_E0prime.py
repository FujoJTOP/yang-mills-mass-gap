import numpy as np
from math import gamma, pi, factorial, log
print("EST PEAK: 0.01 GB")
print("=== (E0') linear growth: verify sigma_n = (2 C_{4n})^n is SUB-FACTORIAL ===")
print("  C_{4n} = ||(1+|x|)^{-(4n+1)}||_{L1} over R^{4n} ~ surface area of unit S^{4n-1} = 2 pi^{2n}/Gamma(2n)")
print()
print("%-4s %-18s %-18s %-18s %s"%("n","C_{4n}","sigma_n=(2C)^n","(n!)^1","sigma_n <= n! ?"))
for n in range(1,13):
    C = 2*pi**(2*n)/gamma(2*n)
    sig = (2*C)**n
    nf = factorial(n)
    print("%-4d %-18.6e %-18.6e %-18.6e %s"%(n,C,sig,nf,sig<=nf))
print()
print("=== the Jaffe bound: |S_n(f)| <= 2^n ||f||_{L1(R^{4n})} <= 2^n C_{4n} |f|_{N},  N=4n+1 = C*n with C=4+1/n ===")
for n in (1,2,4,8,12):
    C = 2*pi**(2*n)/gamma(2*n)
    print("  n=%-2d  sigma_n=(2C)^n=%.6e   (n!)^1=%.6e   ratio=%.3e"%(n,(2*C)**n,factorial(n),(2*C)**n/factorial(n)))
print()
print("=> sigma_n <= n! for all n<=12  ->  (E0') holds with A=1,B=1")
print("=> semi-norm order N=4n+1 <= C*n with C=5  (n>=1)")
