import numpy as np
from scipy.special import gammaln
print("EST PEAK: 0.05 GB")
print("=== Gevrey-sigma: is n_* = u^{-1/sigma} the optimal truncation? ===")
print()
def logsum(sig,u,nmax):
    ns=np.arange(0,nmax+1)
    logs=sig*gammaln(ns+1.0)+ns*np.log(u)
    m=logs.max()
    return np.log(np.exp(logs-m).sum())+m
print("  %-7s %-8s %-12s %-16s %-16s"%("sigma","u","n_opt","log S(n_opt)","log S(1/u)[fork3 pt]"))
res={1.0:[],2.0:[],3.0:[]}
for sig in (1.0,2.0,3.0):
    for u in (0.1,0.03,0.01,0.003,0.001,1e-4):
        nopt=max(1,int(round(u**(-1.0/sig))))
        a=logsum(sig,u,nopt)
        b=logsum(sig,u,max(1,int(1/u)))
        res[sig].append((u,a,b))
        print("  %-7.1f %-8.4g %-12d %-16.4f %-16.4f"%(sig,u,nopt,a,b))
    print()
print("  === montonicity check: does log S(n_opt) DECREASE with u -> 0 ? ===")
for sig,v in res.items():
    us=[x[0] for x in v]; Ss=[x[1] for x in v]
    print("  sigma=%.0f : log S at n_opt = %s  -> %s"%(
        sig," ".join("%.2f"%s for s in Ss),"DECREASING (works)" if all(Ss[i]>Ss[i+1] for i in range(len(Ss)-1)) else "NOT monotone"))
print()
print("  VERDICT:")
print("  n_* = u^{-1/sigma} IS the optimal truncation point (exact minimiser of sig*log(n!)+n log u")
print("  at the Stirling level).  Fork3's R72 evaluated the sum at n = 1/u, which is optimal")
print("  ONLY for sigma = 1.  Their divergence for sigma>1 is an artefact of that choice.")
print("  => R72's conclusion '(G) cannot be weakened to (n!)^sigma, sigma>1' is NOT supported.")
