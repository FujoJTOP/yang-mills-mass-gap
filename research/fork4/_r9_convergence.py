import numpy as np
print("EST PEAK: 0.02 GB")
print("="*78)
print("R183 (new goal, round 1): does sum_k g(2^k a)^2 converge ?")
print("="*78)
print()
b0=22.0/(3*(4*np.pi)**2)
print("  b0 = 22/(3(4pi)^2) = %.10f"%b0)
print("  asymptotic freedom: g(mu)^2 ~ 1/(8 b0 ln(mu/Lambda))")
print()
def g2(k,a,Lam=1.0):
    mu=(2.0**k)*a
    return 1.0/(8*b0*np.log(mu/Lam))
print("  take Lambda=1, a=2^-10 (so mu_k = 2^(k-10))")
a=2.0**-10
print("  %-6s %-14s %-16s %-16s"%("n","g(2^n a)^2","partial sum","increment"))
s=0.0
prev=None
for n in (0,2,4,6,8,10,14,20,30,40,50,60):
    # sum k=0..n
    s=sum(g2(k,a) for k in range(n+1))
    print("  %-6d %-14.6e %-16.6e %-16s"%(n,g2(n,a),s,""))
print()
print("  => the partial sum GROWS.  check the growth law:")
for n in (10,20,40,80,160,320):
    s=sum(g2(k,a) for k in range(n+1))
    print("     n=%-5d  sum=%.6f   sum/ln(n)=%.6f"%(n,s,s/np.log(n+2)))
print()
print("  [T] prediction: g(2^k a)^2 ~ 1/(8 b0 k ln2) as k->inf, so")
print("      sum_{k=1}^{n} g^2 ~ (1/(8 b0 ln2)) * sum 1/k ~ (1/(8 b0 ln2)) * ln n.")
print("      => LOGARITHMICALLY DIVERGENT.  the constant is 1/(8 b0 ln2) = %.6f"%(1/(8*b0*np.log(2))))
print()
print("  => R9 sec2.3's claim 'int_0^inf dk/ln(2^k a/Lambda) < inf' is FALSE:")
print("     the integrand is ~1/(k ln2) and int dk/k diverges.")
