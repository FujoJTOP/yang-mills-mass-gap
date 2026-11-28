import numpy as np
from scipy.special import gammaln
print("EST PEAK: 0.05 GB")
print("=== growing sigma_n: do the truncation sums stay bounded? ===")
print()
NMAX=200000
ns=np.arange(0,NMAX+1,dtype=float)
lg=np.log(np.maximum(ns,1.0))
GL=gammaln(ns+1.0)
phis={
 "phi = 3 log n  (=Gevrey-3)":   3.0*GL,
 "phi = (log n)^2":              lg*lg*ns,
 "phi = sqrt(n)":                np.sqrt(ns),
 "phi = n":                      ns.copy(),
 "phi = n log n  (=Gevrey-1)":   GL,
}
print("  %-30s %-10s %-10s %-10s %-10s"%("phi(n)","u=1e-3","1e-6","1e-9","1e-12"))
for name,ph in phis.items():
    row="  %-30s"%name
    for u in (1e-3,1e-6,1e-9,1e-12):
        logs=ph+ns*np.log(u)
        # truncate at argmin
        i=int(np.argmin(logs))
        m=logs[i]
        S=float(np.exp(logs[:i+1]-m).sum())
        val=np.log(S)+m
        row+="%-10.4f"%val
    print(row)
print()
print("  READ: a bounded (or -> -inf) log S means the truncation works.")
print("        log S -> +inf means it fails.")
print()
print("  === the criterion: geometric control holds while phi(n)+n phi'(n) <= log(1/u) ===")
for name,ph in phis.items():
    d=np.gradient(ph)
    crit=ph+ns*d
    # find where crit first exceeds log(1/1e-6)
    target=np.log(1e6)
    idx=np.argmax(crit>=target) if np.any(crit>=target) else -1
    print("  %-30s n_*(u=1e-6) = %-10s   ratio phi/(n log n) at n=1e4 : %.4f"%(
        name, idx if idx>0 else ">2e5", ph[10000]/(10000*np.log(10000))))
