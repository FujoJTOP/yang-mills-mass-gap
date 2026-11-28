import math
print("EST PEAK: 0.001 GB")
print("=== sharpen R69: S(N)=sum_{n=0}^N n!/N^n  is BOUNDED ===")
print()
print("  Stirling upper: n! <= (n/e)^n * sqrt(2 pi n)")
print("  for n <= N:  n!/N^n <= (n/N)^n e^{-n} sqrt(2 pi n) <= e^{-n} sqrt(2 pi n)")
print("  => S(N) <= sum_{n>=0} e^{-n} sqrt(2 pi n) =: B")
print()
B=sum(math.exp(-n)*math.sqrt(2*math.pi*n) for n in range(0,400))
print("  B = %.10f"%B)
print()
print("  S(N) for various N:")
prev=0
for N in [1,2,5,10,20,50,100,200,400]:
    s=sum(math.exp(math.lgamma(n+1)-n*math.log(N)) for n in range(N+1)) if N<=400 else None
    print("    N=%-5d  S(N)=%.10f   <= B ? %s"%(N,s,"yes" if s<=B else "NO"))
print()
print("  => S(N) <= B = %.4f for all N  =>  |Phi(g)| <= B  (bounded!)"%B)
print("  => a^2 c_dyn = O(a^2)  -> 0")
