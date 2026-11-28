import numpy as np
print("EST PEAK: 0.05 GB")
print("=== (S1): what is the WEAKEST growth condition on c_n for optimal truncation? ===")
print()
print("  model: |c_n| <= C A^n exp(n phi(n)) ,  t = g^2 -> 0 ,  u := -log(A t) -> +inf")
print("  first omitted term at truncation index n:   |c_n| t^n  ~  exp(-u n + n phi(n)) = exp(f(n))")
print("  f(n) = n(phi(n) - u) ;  f'(n) = phi(n) + n phi'(n) - u = 0 at n = n_*")
print("  => f(n_*) = -n_*^2 phi'(n_*)")
print("  => optimal truncation error -> 0  IFF  n_*^2 phi'(n_*) -> +inf (as u -> inf)")
print()
print("  === test several phi ===")
print("  %-26s %-22s %-14s %s"%("phi(n)","n^2 phi'(n)","-> inf?","Gevrey order?"))
def nstar(phi,phip,u):
    # solve phi(n)+n phi'(n) = u  by bisection on increasing function
    lo,hi=1.0,1e14
    g=lambda n: phi(n)+n*phip(n)-u
    if g(lo)>=0: return lo
    for _ in range(200):
        mid=np.sqrt(lo*hi)
        if g(mid)<0: lo=mid
        else: hi=mid
    return np.sqrt(lo*hi)
tests=[
 ("s log n  (Gevrey-s)", lambda n: np.log(n), lambda n: 1/n, "s"),
 ("s (log n)^0.5",       lambda n: np.sqrt(np.log(n)), lambda n: 0.5/(n*np.sqrt(np.log(n))), "weaker"),
 ("s log log n",         lambda n: np.log(np.log(n)) if n>np.e else 0.0, lambda n: 1/(n*np.log(n)) if n>np.e else 0.0, "much weaker"),
 ("s (log n)^p, p=2",    lambda n: np.log(n)**2, lambda n: 2*np.log(n)/n, "weaker"),
 ("B n^(beta-1), beta=.5", lambda n: 0.5/n**0.5, lambda n: -0.25/n**1.5, "VERY weak"),
 ("const (finite radius)", lambda n: 0.0, lambda n: 0.0, "-"),
]
for name,phi,phip,note in tests:
    u=50.0
    ns=nstar(phi,phip,u)
    val=ns*ns*phip(ns)
    print("  %-26s n*=%8.2e   n*^2phi'=%+11.4e   %-6s  %s"%(name,ns,val,"YES" if val>1 else "no",note))
print()
print("  === CHECK: the Gevrey-s case has a CLOSED form ===")
print("  phi = s log n  =>  f(n_*) = -s exp(u/s - 1)  (exponentially negative)")
u=50.0; s=1.0
print("  u=%.1f s=%.1f : f(n_*) = %.4f  =>  error ~ e^f = %.3e"%(u,s,-s*np.exp(u/s-1),np.exp(-s*np.exp(u/s-1))))
print()
print("  === and translate to a-dependence: u = -log(A t), t ~ 2/(b0 L), L = log(1/a) ===")
print("  u ~ log L + const  =>  f(n_*) = -s exp(u/s-1) ~ -s L^{1/s} e^{-1} A^{-1/s}")
print("  => error ~ exp(-c L^{1/s}) ; a^2 * that -> 0 for ANY finite s  (matches round 92)")
print()
print("  === KEY FINDING ===")
print("  the condition n^2 phi'(n) -> inf is STRICTLY WEAKER than 'phi = s log n' (finite Gevrey).")
print("  e.g. phi = s (log n)^{1/2} gives log|c_n| = s n sqrt(log n)  <<  s n log n  (Gevrey-s).")
print("  and phi = s log log n gives log|c_n| = s n log log n  <<  s n sqrt(log n).")
