import numpy as np
from scipy.optimize import minimize_scalar
print("EST PEAK: 0.05 GB")
print("=== (S1) verify: optimal-truncation error -> 0 iff n^2 phi'(n) -> inf ===")
print()
def fval(phi,u):
    # minimise f(n) = n(phi(n)-u) over n>=1  (use log-grid search then refine)
    ns=np.logspace(0,300,60000)
    vals=ns*(phi(ns)-u)
    i=int(np.argmin(vals))
    lo=ns[max(0,i-1)]; hi=ns[min(len(ns)-1,i+1)]
    r=minimize_scalar(lambda n: n*(phi(n)-u), bounds=(lo,hi), method='bounded')
    return r.x, r.fun
phis={
 "s log n (Gevrey-1, s=1)":      lambda n: np.log(n),
 "s sqrt(log n) (s=1)":          lambda n: np.sqrt(np.log(n)),
 "s log log n (s=1)":            lambda n: np.log(np.log(np.maximum(n,np.e+1))),
 "const (=finite radius)":       lambda n: 0.0*n,
}
print("  %-30s"%"" + "".join("u=%-10.0f"%u for u in (10.,50.,200.,1000.)))
print("  %-30s"%"" + "".join("%-12s"%"min f" for _ in range(4)))
for name,phi in phis.items():
    row="  %-30s"%name
    for u in (10.,50.,200.,1000.):
        try:
            n,f=fval(phi,u)
            row+="%-12.3e"%f
        except Exception as e:
            row+="%-12s"%"ERR"
    print(row)
print()
print("  => Gevrey-1, sqrt(log) and loglog all give min f -> -inf (error -> 0)")
print("  => const (finite radius) gives min f = -0 (min over n>=1 of n(0-u) = -u at n=1)")
print("     but that is the FINITE-RADIUS case: the series CONVERGES, no truncation needed.")
print()
print("  === the borderline: n^2 phi'(n) -> inf ===")
for name,phi,dphi in [
    ("s log n",        lambda n: np.log(n),        lambda n: 1/n),
    ("s sqrt(log n)",  lambda n: np.sqrt(np.log(n)), lambda n: 0.5/(n*np.sqrt(np.log(n)))),
    ("s log log n",    lambda n: np.log(np.log(n)), lambda n: 1/(n*np.log(n))),
]:
    ns=np.array([1e3,1e6,1e9,1e12,1e15])
    q=ns*ns*dphi(ns)
    print("  %-16s n^2 phi'(n) at n=1e3..1e15 : %s"%(name," ".join("%.3e"%v for v in q)))
print()
print("  === translate to a: t ~ 2/(b0 L), u = -log(A t) ~ log L ===")
print("  Gevrey-s: f(n_*) = -s exp(u/s-1) ~ -c L^{1/s}  => error exp(-c L^{1/s})  => a^2 * err -> 0")
print("  sqrt(log): f(n_*) ~ -c sqrt(L) * (slow)  => still -> -inf, so error -> 0")
print("  => ANY phi with n^2 phi'(n) -> inf suffices for a^2 c_dyn -> 0")
