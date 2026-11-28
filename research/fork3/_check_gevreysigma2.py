import math
print("EST PEAK: 0.02 GB")
print("=== correct optimal truncation for Gevrey-sigma ===")
print()
print("  ln t_n = sigma*lgamma(n+1) + n*ln u ~ sigma(n ln n - n) + n ln u")
print("  d/dn = sigma*ln n + ln u = 0  =>  n_* = u^{-1/sigma}")
print("  at n_*:  ln t = -sigma*n_*  =>  t_{n_*} ~ e^{-sigma u^{-1/sigma}}  (SUPER small)")
print("  => sum is dominated by first terms => BOUNDED")
print()
def S(sig,u,Nmax=4000000):
    nstar=int(u**(-1.0/sig))+1
    tot=0.0
    for n in range(0,nstar+1):
        lt=sig*math.lgamma(n+1)+n*math.log(u)
        if lt<-745: continue
        tot+=math.exp(lt)
    return nstar,tot
print("  %-8s %-10s %-10s %-16s"%("sigma","u","n_*","S(n_*)"))
for sig in [0.5,1.0,1.5,2.0,3.0]:
    for u in [1e-4,1e-8]:
        n,s=S(sig,u)
        print("  %-8.2f %-10.0e %-10d %-16.10f"%(sig,u,n,s))
print()
print("  => S ~ 1 + u + ... for ALL sigma>0 : fork2 is RIGHT, my R72 was WRONG.")
print()
print("  === where did my R72 go wrong? ===")
print("  I truncated at N=floor(1/u) and evaluated the n=N term:")
for sig in [1.0,2.0]:
    u=1e-4
    nN=int(1/u)
    lt=sig*math.lgamma(nN+1)+nN*math.log(u)
    nst=int(u**(-1.0/sig))
    lts=sig*math.lgamma(nst+1)+nst*math.log(u)
    print("    sigma=%.1f u=1e-4:  ln t(1/u)=%.3e ; ln t(n_*)=%.3e ; n_*=%.1f"%(sig,lt,lts,nst))
print()
print("  => for sigma=2, n_*=100 << 1/u=10000; truncating at 1/u goes FAR PAST")
print("     the minimum, where terms GROW.  That was my error: I used the wrong n_*.")
