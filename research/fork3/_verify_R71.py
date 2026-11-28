import math
print("EST PEAK: 0.001 GB")
print("=== verify R71 ?4: is S_sigma(N)=sum_{n=0}^N (n!)^sigma / N^n bounded for sigma>1? ===")
print()
def S(sig,N):
    tot=0.0
    for n in range(N+1):
        lg=sig*math.lgamma(n+1)-n*math.log(N)
        tot+=math.exp(lg)
        if tot>1e300: return float('inf')
    return tot
print("  %-8s %-14s %-14s %-14s %-14s"%("N","sigma=1.0","sigma=1.1","sigma=1.5","sigma=2.0"))
for N in [5,10,20,50,100,200]:
    row=[S(s,N) for s in (1.0,1.1,1.5,2.0)]
    print("  %-8d %-14.6g %-14.6g %-14.6g %-14.6g"%(N,*row))
print()
print("  => sigma=1 bounded (~1); sigma>1 BLOWS UP (as predicted by")
print("     the n=N term (n!)^sigma/N^n ~ N^{N(sigma-1)} e^{-sigma N},")
print("     which -> 0 only if sigma=1 exactly).")
print()
print("  => R71's claim that (G) can be weakened to (n!)^sigma is WRONG for sigma>1.")
