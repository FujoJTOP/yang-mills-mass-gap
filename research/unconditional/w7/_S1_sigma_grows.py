import numpy as np
from scipy.special import gammaln
print("EST PEAK: 0.09 GB   (arrays capped at 2e6)")
print("=== can sigma itself GROW with n?  |c_n| <= K^n (n!)^{sigma_n} ===")
print()
print("  term ratio |c_{n+1}|/|c_n|*u ~ u * exp( phi(n) + n phi'(n) ) ,  phi(n) = sigma_n log n")
print("  geometric control needs phi(n)+n phi'(n) <= log(1/u) for n < n_*")
print()
print("  phi(n) = sig * log n          : phi + n phi' = sig log n + sig  -> linear in log n   OK")
print("  phi(n) = (log n)(log n)       : phi + n phi' = (log n)^2 + 2 log n                  OK")
print("  phi(n) = n^{1/2}              : phi + n phi' = n^{1/2} + (1/2) n^{1/2}              OK")
print("  phi(n) = n                    : phi + n phi' = n + n = 2n                            OK")
print("  => phi may grow like n^beta with beta<=1 ?  check numerically below.")
print()
def logS(phi, u, nmax, cap=2_000_000):
    n=int(min(nmax,cap))
    ns=np.arange(0,n+1,dtype=float)
    logs=phi(ns)+ns*np.log(u)
    m=logs.max()
    return np.log(np.exp(logs-m).sum())+m, n
print("  %-26s %-9s %-12s %-14s"%("phi(n)","u","n_used","log S"))
for name,phi in [
  ("sig log n (sig=3)",      lambda n: 3*gammaln(n+1.0)),
  ("(log n) log n",          lambda n: np.where(n>1, np.log(np.maximum(n,1))*gammaln(n+1.0)*0+np.log(np.maximum(n,1))*np.log(np.maximum(n,1))*n, 0)),
  ("sqrt(n)",                lambda n: np.sqrt(n)),
  ("n",                      lambda n: n),
]:
    for u in (1e-4,1e-8,1e-12):
        # truncate at the minimiser of phi(n)+n log u
        nmax=1
        while nmax<2_000_000:
            if phi(np.array([nmax],dtype=float))[0] + nmax*np.log(u) > phi(np.array([nmax*2],dtype=float))[0] + (nmax*2)*np.log(u):
                break
            nmax*=2
        v,nn=logS(phi,u,nmax)
        print("  %-26s %-9.0e %-12d %-14.4f"%(name,u,nn,v))
    print()
print("  (if log S stays bounded as u -> 0, the truncation works; if it grows, it fails)")
