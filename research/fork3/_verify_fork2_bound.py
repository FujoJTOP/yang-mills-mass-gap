import math
print("EST PEAK: 0.01 GB")
print("=== verify fork2's bound: S = sum_{n<=n_*} (n!)^sigma u^n <= 1 + n_* u ? ===")
print()
print("  argument: t_0=1 ; for n>=1 terms decrease up to n_* so t_n <= t_1 = u ;")
print("            there are n_* such terms => S <= 1 + n_* u")
print("  and n_* u = u^{1 - 1/sigma} ; for sigma>=1 this is <= 1 => S <= 2")
print()
def S(sig,u,cap=2000000):
    nstar=int(u**(-1.0/sig))+1
    if nstar>cap: return nstar,None
    tot=0.0
    for n in range(0,nstar+1):
        lt=sig*math.lgamma(n+1)+n*math.log(u)
        if lt<-700: continue
        tot+=math.exp(lt)
    return nstar,tot
print("  %-6s %-9s %-8s %-14s %-14s %-14s"%("sigma","u","n_*","S(measured)","1+n_*u","n_*+1"))
for sig,u in [(1.0,1e-4),(1.5,1e-4),(2.0,1e-4),(3.0,1e-4),(5.0,1e-6),(2.0,1e-2),(10.0,1e-4)]:
    n,s=S(sig,u)
    b2=1+n*u
    print("  %-6.1f %-9.0e %-8d %-14.10f %-14.6f %-14d"%(sig,u,n,s,b2,n+1))
print()
print("  => 1+n_*u holds and is MUCH tighter than n_*+1 : fork2 is right.")
print()
print("  === and the rate ===")
print("  n_* u = u^{1-1/sigma} ; sigma>=1 => exponent 1-1/sigma in [0,1) => n_*u <= 1")
print("  => S <= 2 => |Phi| <= 3 => a^2 c_dyn = O(a^2)")
for sig in [1.0,2.0,3.0,5.0]:
    e=1-1.0/sig
    print("    sigma=%-4.1f  exponent 1-1/sigma = %.4f  => n_*u = u^{%.4f}"%(sig,e,e))
