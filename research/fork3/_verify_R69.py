import math
print("EST PEAK: 0.001 GB")
print("=== verify R69's truncation bound: S(N) = sum_{n=0}^{N} n! (1/N)^n ===")
print()
print("  N     S(N)            S(N)/N        (N+1)e")
for N in [1,2,5,10,20,50,100,200,500]:
    s=sum(math.factorial(n)*(1.0/N)**n for n in range(N+1))
    print("  %-6d %-16.8f %-14.8f %-10.2f"%(N,s,s/N,(N+1)*math.e))
print()
print("  => S(N) <= (N+1)e holds (hugely loose) AND S(N) = O(1) in fact.")
print("  => the O(1/N) = O(g^2) bound is valid.")
print()
print("=== and the consequence ===")
print("  a^2 * Phi(g) <= a^2 * (e/(K g^2)) = O(a^2 ln(1/a)) -> 0")
for a in [0.1,0.01,0.001,0.0001]:
    print("    a=%-10.5f  a^2 ln(1/a) = %.12f"%(a,a*a*math.log(1/a)))
