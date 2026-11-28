import math,time
t0=time.time()
print("EST PEAK: 0.01 GB")
def guard():
    if time.time()-t0>150:
        print("TIME GUARD at %.0fs"%t0); raise SystemExit(3)
print("=== Gevrey-sigma: optimal truncation n_* = u^{-1/sigma} ===")
print()
print("  ln t_n = sigma*lgamma(n+1)+n*ln u ;  d/dn = sigma*ln n + ln u = 0  =>  n_*=u^{-1/sigma}")
print("  at n_*: ln t = -sigma*n_*  =>  t_{n_*} ~ e^{-sigma u^{-1/sigma}}  (super small)")
print()
def S(sig,u):
    nstar=int(u**(-1.0/sig))+1
    tot=0.0
    for n in range(0,nstar+1):
        guard()
        lt=sig*math.lgamma(n+1)+n*math.log(u)
        if lt<-700: continue
        tot+=math.exp(lt)
    return nstar,tot
print("  %-8s %-10s %-10s %-16s"%("sigma","u","n_*","S(n_*)"))
for sig in [1.0,1.5,2.0,3.0]:
    for u in [1e-2,1e-4]:
        n,s=S(sig,u)
        print("  %-8.2f %-10.0e %-10d %-16.12f"%(sig,u,n,s))
print()
print("  => S(n_*) ~ 1 + u + O(u^2) for ALL sigma >= 1 : fork2 RIGHT, my R72 WRONG.")
print()
print("  === my R72's error ===")
print("  I truncated at N=floor(1/u).  For sigma>1 the minimum is at n_*=u^{-1/sigma} << 1/u,")
print("  so truncating at 1/u goes PAST the minimum where terms grow again.")
for sig in [1.0,2.0]:
    u=1e-4
    nstar=u**(-1.0/sig)
    nN=1/u
    lts=sig*math.lgamma(int(nstar)+1)+int(nstar)*math.log(u)
    ltN=sig*math.lgamma(int(nN)+1)+int(nN)*math.log(u)
    print("    sigma=%.1f: n_*=%8.1f (ln t=%.2f)   N=1/u=%8.1f (ln t=%.4g)"%(sig,nstar,lts,nN,ltN))
print()
print("  elapsed %.1fs"%(time.time()-t0))
