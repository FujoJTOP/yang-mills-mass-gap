import numpy as np, math
print("EST PEAK: 0.02 GB")
print("=== verify fork3 R84: K = 1/pi^2 = 0.1013 ? ===")
print()
print("  step 1: (4n-1)!!/n! ~ n^n (16/e)^n ?")
for n in (10,50,200):
    c=float(np.prod(np.arange(1,4*n,2)))/math.factorial(n) if n<=50 else None
    pred=n**n*(16/np.e)**n
    if c: print("   n=%-4d exact=%-18.6e   n^n(16/e)^n=%-18.6e   ratio=%.6f"%(n,c,pred,c/pred))
    else: print("   n=%-4d (skip exact)  n^n(16/e)^n=%.6e"%(n,pred))
print("   ln(16/e) = %.6f   (matches the 1.7726 in c_n ~ n(log n + 1.7726))"%(np.log(16/np.e)))
print()
print("  step 2: multiply by the loop factor (16 pi^2)^{-n}")
print("   c_n ~ n^n (16/e)^n (16 pi^2)^{-n} = n^n (16/(e*16*pi^2))^n = n^n (1/(pi^2 e))^n")
print("   ln(1/(pi^2 e)) = %.6f"%(np.log(1/(np.pi**2*np.e))))
print()
print("  step 3: divide by n! ~ (n/e)^n :  n^n cancels")
print("   c_n/n! ~ (1/(pi^2 e))^n * e^n = (1/pi^2)^n")
print("   ln(1/pi^2) = %.6f"%(np.log(1/np.pi**2)))
print()
print("   K = 1/pi^2 = %.10f      e^{-2.2895} = %.10f"%(1/np.pi**2, np.exp(np.log(1/np.pi**2))))
print()
print("  === CHECK: is the series still asymptotic despite K<1 ? ===")
print("   bound: sum K^n n! g^{2n} ; term ratio = (n+1)K g^2 -> infinity for ANY g != 0")
for g2 in (1e-4,1e-2,1.0):
    K=1/np.pi**2
    print("   g^2=%-8.0e : first 4 terms of K^n n! g^{2n} = %s"%(
        g2," ".join("%.4e"%(K**n*math.factorial(n)*g2**n) for n in range(4))))
print("   => every g>0 diverges => (G) is an ASYMPTOTIC (not convergent) bound; K<1 is fine.")
print()
print("  === and sigma>1: with |c_n| <= K^n (n!)^2 the series is even more divergent ===")
print("   => (G) is about the asymptotic growth rate, not about convergence.")
