import numpy as np
print("EST PEAK: 0.01 GB")
# Fork-2's counterexample:  dnu = delta_0 + e^{-(s-1)} ds on [1,inf),  ||nu|| = 2,  m = 0
# Gamma(k) = 1 + e^{-k}/(k+1)
def Gamma(k): return 1.0 + np.exp(-k)/(k+1.0)
G0=Gamma(0)
print("||nu|| = Gamma(0) = %.10f"%G0)
print()
print("=== (A) fork-2's definition: a_k = -ln Gamma(k)   (NO /Gamma(0)) ===")
print("%-6s %-16s %-16s %s"%("k","Gamma(k)","a_k/k","a_k/k >= m (=0)?"))
for k in (1,2,5,10):
    ak=-np.log(Gamma(k)); print("%-6d %-16.10f %-16.10e %s"%(k,Gamma(k),ak/k,ak/k>=0))
print("  -> VIOLATION confirmed (fork-2 is right about THIS definition)")
print()
print("=== (B) my definition (FORK4-R14 line 14): a_k = -ln(Gamma(k)/Gamma(0)) ===")
print("%-6s %-18s %-16s %s"%("k","Gamma(k)/Gamma(0)","a_k/k","a_k/k >= m (=0)?"))
for k in (1,2,5,10):
    r=Gamma(k)/G0; ak=-np.log(r); print("%-6d %-18.10f %-16.10f %s"%(k,r,ak/k,ak/k>=0))
print("  -> NO violation: with the /Gamma(0) normalization the ||nu|| factor cancels")
print()
print("=== proof that normalization cancels for ANY finite positive measure ===")
print("  Gamma(k) = int e^{-ks} dnu ;  Gamma(0) = ||nu||")
print("  Gamma(k) <= e^{-km} ||nu|| = e^{-km} Gamma(0)  =>  Gamma(k)/Gamma(0) <= e^{-km}")
print("     =>  a_k/k = -(1/k) ln[Gamma(k)/Gamma(0)]  >=  m")
print("  Gamma(k) >= e^{-kS} ||nu|| = e^{-kS} Gamma(0)  =>  Gamma(k)/Gamma(0) >= e^{-kS}")
print("     =>  a_k/k <= S")
print("  => both bounds hold WITHOUT any normalization premise.")
print()
print("=== random test: 2000 UNnormalized measures (||nu|| up to 3), my definition ===")
rng=np.random.default_rng(7); bad=0; tot=0
for trial in range(2000):
    n=rng.integers(2,5)
    s=np.sort(rng.uniform(0.2,2.0,n)); w=rng.uniform(0.2,1.5,n)   # weights NOT normalized
    m=s.min(); S=s.max()
    G=np.array([np.sum(w*np.exp(-k*s)) for k in range(0,13)])
    a=-np.log(G[1:]/G[0]); ak=a/np.arange(1,13)
    tot+=1
    if not (np.all(ak>=m-1e-12) and np.all(ak<=S+1e-12)): bad+=1
print("  violations of m <= a_k/k <= S : %d/%d"%(bad,tot))
