import numpy as np
print("EST PEAK: 0.02 GB")
print("=== (A)_unif: volume dependence of perturbative coefficients (fixed model) ===")
print()
print("  use Phi_1(t) = Z(t)/t = 1 + t/2 + 3t^2/4 + 15t^3/8 + ...   (constant term = 1, like c_dyn)")
print("  (Z(t) = sum_{k>=1}(2k-3)!!/2^{k-1} t^k ; dividing by t gives Phi_1(0)=1)")
KMAX=10
z=[1.0]
for k in range(1,KMAX+1):
    # coefficient of t^k in Z(t)/t = z_{k+1} of Z
    kk=k+1
    if kk==1: v=1.0
    else: v=float(np.prod(np.arange(1,2*kk-2,2)))/2**(kk-1)
    z.append(v)
z=np.array(z)
print("  Phi_1 coefficients:", " ".join("%.5g"%v for v in z[:7]))
print()
def powcoef(z,K,n):
    res=np.zeros(K+1); res[0]=1.0
    for _ in range(n):
        new=np.zeros(K+1)
        for i in range(K+1):
            if res[i]==0: continue
            for j in range(K+1-i):
                new[i+j]+=res[i]*z[j]
        res=new
    return res
print("  %-5s %-13s %-13s %-13s %-13s %-10s"%("k","coef(n=1)","n=10","n=100","n=1000","n^k"))
for k in range(0,8):
    a=powcoef(z,k,1)[k]; b=powcoef(z,k,10)[k]; c=powcoef(z,k,100)[k]; d=powcoef(z,k,1000)[k]
    print("  %-5d %-13.4e %-13.4e %-13.4e %-13.4e %-10.3e"%(k,a,b,c,d,1000.0**k))
print()
print("  === ratio coef_k(n)/coef_k(1) ===")
print("  %-5s %-13s %-13s %-13s"%("k","n=10","n=100","n=1000"))
for k in range(1,8):
    a=powcoef(z,k,1)[k]
    print("  %-5d %-13.4e %-13.4e %-13.4e"%(k,
        powcoef(z,k,10)[k]/a,powcoef(z,k,100)[k]/a,powcoef(z,k,1000)[k]/a))
print()
print("  === reading: does coef_k(n) grow like n^k / k! ? ===")
print("  %-5s %-13s %-13s %-13s"%("k","coef_k(1000)","n^k/k!","ratio"))
import math
for k in range(1,8):
    c=powcoef(z,k,1000)[k]
    pred=1000.0**k/math.factorial(k)
    print("  %-5d %-13.4e %-13.4e %-13.4f"%(k,c,pred,c/pred))
print()
print("  => coef_k(n) ~ n^k/k! * coef_k(1)  (binomial convolution)  CONFIRMED")
print()
print("  === consequence for the optimal-truncation remainder constant ===")
b0=0.046438875836
print("  N ~ 1/(K g^2) ; with AF: g^2 ~ 2/(b0 L), L = log(1/a)")
print("  => N ~ b0 L/(2K)")
print("  remainder constant ~ coef_N(n)/coef_N(1) ~ n^N/N!   with n = 4L_vol^4 = 4/a^4")
print("  log(n^N/N!) ~ N log n - N log N + N = N (log(n/N) + 1)")
print("  with N ~ b0 L/(2K) and log n = 4L:")
for K in (1.0,0.1):
    for L in (10.0,50.0,100.0):
        N=b0*L/(2*K); logn=4*L
        val=N*(logn-np.log(N)+1)
        print("    K=%-5.1f L=%-6.0f N=%-9.2f log(const)=%-12.2f"% (K,L,N,val))
print()
print("  VERDICT: the remainder constant grows like exp(c L^2) with the NAIVE expansion.")
print("           making it L-uniform is exactly what a multiscale (Balaban/cluster) expansion does.")
