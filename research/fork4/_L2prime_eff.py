import numpy as np
print("EST PEAK: 0.01 GB")
print("=== L2 IMPROVEMENT:  a_k - a_{k-1}  vs  a_k/k  ===")
print("  claim:  m <= a_k - a_{k-1} <= a_k/k   (concavity of a_k, a_0=0)")
print("  and both decrease to m.")
print()
def vals(s,w,K=12):
    G0=np.sum(w)
    G=np.array([np.sum(w*np.exp(-k*s)) for k in range(0,K+1)])
    a=-np.log(G/G0)                     # a_0 = 0
    ratio=a[1:]/np.arange(1,K+1)        # a_k/k
    eff=a[1:]-a[:-1]                    # a_k - a_{k-1}
    return ratio, eff
tests={
 "delta_{1.5}":(np.array([1.5]),np.array([1.0])),
 "Unif[0.8,2.4]":(np.linspace(0.8,2.4,20001),None),
 "mix{0.7,1.4,2.6}":(np.array([0.7,1.4,2.6]),np.array([.5,.3,.2])),
 "Unif[0.5,0.6]":(np.linspace(0.5,0.6,5001),None),
 "two:0.2+2.0":(np.array([0.2,2.0]),np.array([.5,.5])),
}
for name,(s,w) in tests.items():
    if w is None: w=np.ones_like(s)/len(s)
    m=s.min()
    r,e=vals(s,w)
    print("  %-16s m=%.4f"%(name,m))
    print("      k:      "+" ".join("%9d"%k for k in range(1,7)))
    print("      a_k/k:  "+" ".join("%9.6f"%x for x in r[:6]))
    print("      eff:    "+" ".join("%9.6f"%x for x in e[:6]))
    print("      eff<=ratio for all k: %s ;  both >= m: %s ;  eff decreasing: %s ; ratio decreasing: %s"%(
        np.all(e<=r+1e-13), np.all(e>=m-1e-12) and np.all(r>=m-1e-12),
        np.all(np.diff(e)<=1e-13), np.all(np.diff(r)<=1e-13)))
print()
print("=== proof sketch ===")
print("  a_0=0, a_k concave (ln Gamma(k) convex, a_k = -lnGamma(k)+lnGamma(0))")
print("  => differences d_k := a_k - a_{k-1} are decreasing")
print("  => average of first k differences  a_k/k  is >= d_k   (decreasing sequence)")
print("  => m <= d_k <= a_k/k  for every k")
print("  => m = inf_k d_k = inf_k a_k/k  (both limits = m by Laplace)")
print()
print("=== random check: 3000 measures (unnormalized) ===")
rng=np.random.default_rng(3); bad_ineq=0; bad_mono=0
for _ in range(3000):
    n=rng.integers(2,5); s=np.sort(rng.uniform(0.2,2.0,n)); w=rng.uniform(0.2,3.0,n)
    r,e=vals(s,w,10)
    if not np.all(e<=r+1e-12): bad_ineq+=1
    if not (np.all(np.diff(e)<=1e-12) and np.all(np.diff(r)<=1e-12)): bad_mono+=1
print("  violations of eff<=a_k/k : %d/3000"%bad_ineq)
print("  violations of monotonicity: %d/3000"%bad_mono)
