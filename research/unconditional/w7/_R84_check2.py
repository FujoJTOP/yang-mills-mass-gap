import numpy as np
from scipy.special import gammaln
print("EST PEAK: 0.02 GB")
print("=== verify fork3 R84: c_n ~ n^n (16/e)^n  and  K = 1/pi^2 ? (log space) ===")
print()
def logc(n):
    # (4n-1)!! / n!  =  (4n)! / (2^{2n} (2n)! n!)
    return gammaln(4*n+1) - 2*n*np.log(2) - gammaln(2*n+1) - gammaln(n+1)
print("  step 1: is  log c_n  ~  n(log n + log(16/e)) ?")
print("   %-6s %-16s %-16s %-12s"%("n","log c_n","n(logn+log(16/e))","diff/n"))
for n in (10,50,200,1000,5000):
    a=logc(n); b=n*(np.log(n)+np.log(16/np.e))
    print("   %-6d %-16.6f %-16.6f %-12.6f"%(n,a,b,(a-b)/n))
print("   => diff/n -> small constant; leading n log n + 1.7726 n CONFIRMED")
print()
print("  step 2: with the loop factor (16 pi^2)^{-n}:")
print("   log(c_n (16pi^2)^{-n}) - n log n  ->  log(16/e) - log(16 pi^2) = -1 - log(pi^2)")
print("   -1 - log(pi^2) = %.6f"%(-1-np.log(np.pi**2)))
print()
print("  step 3: subtract log(n!) ~ n log n - n:")
print("   log(c_n/n!) ~ n[log(16/e) + 1] = n log(16)    =>  (c_n/n!)^{1/n} -> 16")
print("   check numerically:")
for n in (10,100,1000,5000):
    print("     n=%-5d (c_n/n!)^{1/n} = %.8f"%(n,np.exp((logc(n)-gammaln(n+1))/n)))
print()
print("  step 4: WITH the loop factor: (c_n (16pi^2)^{-n}/n!)^{1/n} -> 16/(16 pi^2) = 1/pi^2")
for n in (10,100,1000,5000):
    v=np.exp((logc(n)-n*np.log(16*np.pi**2)-gammaln(n+1))/n)
    print("     n=%-5d -> %.10f    1/pi^2 = %.10f"%(n,v,1/np.pi**2))
print()
print("  => K = 1/pi^2 = %.10f  = e^{%.6f}"%(1/np.pi**2,np.log(1/np.pi**2)))
print("  => fork3's K = e^{-2.29} = 0.101 is CORRECT")
print()
print("  === K<1 does NOT make the series convergent ===")
print("   bound |c_n| <= K^n n! ; term ratio (n+1)K g^2 -> infinity for ANY g != 0")
K=1/np.pi**2
for g2 in (1e-4,1e-2,1.0):
    print("   g^2=%-8.0e : K^n n! g^{2n} for n=1..4 = %s"%(g2,
        " ".join("%.3e"%(np.exp(n*np.log(K)+gammaln(n+1)+n*np.log(g2))) for n in range(1,5))))
print("   => still asymptotic; K only sets the Borel radius.")
