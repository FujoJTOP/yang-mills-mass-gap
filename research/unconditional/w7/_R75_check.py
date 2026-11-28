import numpy as np
from scipy.special import gammaln
print("EST PEAK: 0.05 GB")
print("=== which bound is right: 1/(1-u) [round131, WRONG] vs 1+n_*u [round132] vs n_*+1 [fork3] ===")
print()
CAP=2_000_000
print("  %-7s %-9s %-7s %-14s %-14s %-14s %-14s"%("sigma","u","n_*","S(n_*)","1/(1-u) [WRONG]","1+n_*u [mine]","n_*+1 [fork3]"))
for sig in (1.0,1.5,2.0,3.0,5.0):
    for u in (1e-2,1e-4,1e-6):
        nopt=int(round(u**(-1.0/sig)))
        if nopt>CAP: continue
        ns=np.arange(0,nopt+1)
        logs=sig*gammaln(ns+1.0)+ns*np.log(u)
        m=logs.max()
        S=float(np.exp(logs-m).sum()*np.exp(m))
        mine=1+nopt*u
        f3=nopt+1
        print("  %-7.1f %-9.0e %-7d %-14.10f %-14.6f %-14.6f %-14.1f  mine_ok=%s"%(
            sig,u,nopt,S,1/(1-u),mine,f3,S<=mine*1.0000001))
    print()
print("  === KEY: for sigma >= 1, n_*u = u^{1-1/sig} <= 1 => S <= 2 => |Phi| <= 3 ===")
for sig in (1.0,2.0,3.0,10.0):
    for u in (1e-2,1e-4,1e-6):
        n=u**(-1.0/sig)
        print("   sigma=%-5.1f u=%-9.0e : n_*u = u^{1-1/sig} = %.6e"% (sig,u,n*u))
    print()
print("  => for sigma>=1 the exponent 1-1/sigma >= 0, so n_*u <= 1, so S <= 2 and |Phi| <= 3,")
print("     giving a^2 c_dyn = O(a^2)  -- NOT O(a^2 (ln)^{1/sigma}).")
print("  => fork3's O(a^2 (ln)^{1/sigma}) comes from the weaker bound n_*+1.")
print()
print("  === and sigma<1: n_*u = u^{1-1/sigma} -> infinity, so my bound FAILS there;")
print("      but sigma<1 implies sigma=1 (since (n!)^sig <= n!), so sigma=1 covers it.")
