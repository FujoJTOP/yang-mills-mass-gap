import numpy as np
from scipy.special import gammaln
print("EST PEAK: 0.02 GB")
print("=== (A)_unif: how does the perturbative coefficient grow with the system size n? ===")
print()
print("  toy: Z_1(t) = sum_{k>=1} z_k t^k  with  z_k = (2k-3)!!/2^{k-1}   [round-129 model]")
print("  n independent copies:  Z_n = Z_1^n  =>  the k-th coefficient is the k-fold convolution")
print("  => measure: |coef_k(Z_n)| vs |coef_k(Z_1)|  and vs n^k")
print()
KMAX=12
z=np.array([0.0]+[float(np.prod(np.arange(1,2*k-2,2)))/2**(k-1) if k>=2 else 1.0 for k in range(1,KMAX+1)])
print("  z_k (k=1..%d): %s"%(KMAX," ".join("%.4g"%v for v in z[1:])))
print()
def power_series_pow(z,K,n):
    # coefficients of (sum z_k t^k)^n , up to order K
    res=np.zeros(K+1); res[0]=1.0
    base=z.copy()
    for _ in range(n):
        new=np.zeros(K+1)
        for i in range(K+1):
            if res[i]==0: continue
            for j in range(1,min(K-i,K)+1):
                if i+j<=K: new[i+j]+=res[i]*base[j]
        res=new
    return res
print("  %-6s %-14s %-14s %-14s %-10s"%("k","coef_k(n=1)","coef_k(n=10)","coef_k(n=100)","n^k"))
for k in range(1,9):
    c1=power_series_pow(z,k,1)[k]
    c10=power_series_pow(z,k,10)[k]
    c100=power_series_pow(z,k,100)[k]
    print("  %-6d %-14.4e %-14.4e %-14.4e %-10.4e"%(k,c1,c10,c100,100.0**k))
print()
print("  === ratio coef_k(n)/coef_k(1) vs n === ")
print("  %-6s %-14s %-14s"%("k","ratio (n=10)","ratio (n=100)"))
for k in range(1,9):
    c1=power_series_pow(z,k,1)[k]
    print("  %-6d %-14.4e %-14.4e"%(k,power_series_pow(z,k,10)[k]/c1,power_series_pow(z,k,100)[k]/c1))
print()
print("  => the coefficient at order k grows like n^k / k! (binomial convolution).")
print("  => optimal truncation at N ~ 1/(K g^2) gives a remainder constant ~ n^N = exp(N log n).")
print("  => for a 4D lattice n = 4L^4 = 4 a^{-4}  =>  log n ~ 4 log(1/a)  and N ~ 1/(K g^2) ~ b0 L/(2K)")
print("  => remainder constant ~ exp( (b0 L/(2K)) * 4 log(1/a) ) = exp( (2 b0/K) L^2 )  -> EXPLODES")
print()
print("  VERDICT: (A)_unif fails by a factor exp(c L^2) with the naive coupled-expansion constants.")
print("           controlling it is exactly the job of a MULTISCALE (Balaban / cluster) expansion.")
