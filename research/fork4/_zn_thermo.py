import numpy as np
print("EST PEAK: 0.02 GB")
print("="*78)
print("R61 (6th line): thermodynamic bounds on Z_n = tr(T^n)  -- THE RIGHT DIRECTION")
print("  Z_n = sum_k lam_k^n ;  Z_n - 1 = sum_{k>=2} lam_k^n")
print("  => lam_2 <= (Z_n-1)^{1/n}  for every n  =>  m >= -(1/n) ln(Z_n-1)")
print("  i.e. an UPPER bound on Z_n gives a LOWER bound on m.  (first right-direction route)")
print("="*78)
rng=np.random.default_rng(21)
for rho in (0.9,0.5,0.1,0.01):
    # spectrum: lam1=1, lam2=rho, plus a continuum
    ev=np.concatenate([[1.0,rho],rng.uniform(0,rho*0.999,60)])
    print("\n  rho=%.2f  (m=%.6f)"%(rho,-np.log(rho)))
    print("   %-6s %-16s %-18s %-18s %s"%("n","Z_n-1","-(1/n)ln(Z_n-1)","(Z_n-1)^{1/n}","lower bd on m ok?"))
    ok=True
    for n in (5,20,80,200,500):
        Z=np.sum(ev**n)-1.0
        if Z<=0: continue
        lb=-np.log(Z)/n
        if lb>-np.log(rho)+1e-9: ok=False
        print("   %-6d %-16.6e %-18.8f %-18.8f %s"%(n,Z,lb,Z**(1.0/n),lb<=-np.log(rho)+1e-9))
    print("   all lower bounds valid (<= m):",ok)
print()
print("=== identity:  lim_n -(1/n) ln(Z_n-1) = -ln lam_2 = m ===")
ev=np.concatenate([[1.0,0.3],rng.uniform(0,0.2999,200)])
for n in (50,200,1000,5000):
    Z=np.sum(ev**n)-1.0
    print("   n=%-5d  -(1/n)ln(Z_n-1)=%.8f   m=-ln(0.3)=%.8f"%(n,-np.log(Z)/n,-np.log(0.3)))
print()
print("=== so (I3f) becomes a TEMPORAL finite-size-scaling statement ===")
print("  m >= gamma  <=>  Z_n - 1 <= C e^{-gamma n}  for all n")
print("  i.e. the slab partition function approaches its asymptote 1 at rate e^{-m n}.")
print("  => the slab free energy F_n = -ln Z_n has  F_n - n*f  ~  -e^{-mn}.")
print()
print("  DIRECTION IS NOW CORRECT (upper bound on a thermodynamic quantity -> lower bound on m).")
print("  what is still missing: an independent weak-coupling estimate of Z_n at rate e^{-mn}.")
