import numpy as np
print("EST PEAK: 0.02 GB")
print("="*78)
print("R60 (5th line): G(z) = prod_{k>=2}(1-z*lam_k)  -- product structure & real-rootedness")
print("  D(z)=(1-z)G(z) ; G(0)=1 ; roots of G are exactly 1/lam_k (k>=2), all real and >1")
print("="*78)
rng=np.random.default_rng(9)
lam=np.sort(rng.uniform(0.05,0.6,12))[::-1]   # lam_2..lam_13 (lam_1=1 removed)
print("  lam (k>=2):", np.round(lam,4))
print("  1/lam      :", np.round(1/lam,4))
# G(z) = prod (1 - z lam_k) ; coefficients g_n = (-1)^n e_n
from numpy.polynomial import polynomial as P
coef=np.array([1.0])
for l in lam: coef=np.convolve(coef,np.array([1.0,-l]))
roots=np.roots(coef[::-1])
print("\n  roots of G (numeric):", np.round(np.sort(np.real(roots)),6))
print("  all real & positive? ", np.all(np.abs(np.imag(roots))<1e-9) and np.all(np.real(roots)>0))
print("  smallest root = %.8f ; 1/lam_2 = %.8f ;  m = ln(.) = %.8f"%(np.min(np.real(roots)),1/lam[0],np.log(1/lam[0])))
print()
print("  coefficients g_n = (-1)^n e_n  (e_n = elementary symmetric):")
e=[1.0]
for l in lam: e.append(np.convolve(e,[1.0,l])[-1])
print("   e_n =", np.round(e,6))
print("   signs alternate? ", all(np.sign(coef[n])==(-1)**n for n in range(len(coef))))
print()
print("=== Newton's inequalities (real-rooted => e_n^2 >= e_{n-1} e_{n+1} * (n+1)(N-n+1)/(n(N-n)) ) ===")
N=len(lam)
ok=True
for n in range(1,N):
    lhs=e[n]**2
    rhs=e[n-1]*e[n+1]*(n+1)*(N-n+1)/(n*(N-n))
    if lhs<rhs-1e-9: ok=False
    print("   n=%-2d  e_n^2=%.8f   rhs=%.8f   ok=%s"%(n,lhs,rhs,lhs>=rhs-1e-9))
print("  Newton holds for all n:",ok)
print()
print("=== CIRCULARITY ===")
print("  Newton/Fujiwara/Cauchy bounds express the roots IN TERMS OF the e_n,")
print("  and e_n are determined by the lam_k, which is what we want.")
print("  => a root bound is useful ONLY if some e_n can be bounded independently.")
print("  e_1 = sum_{k>=2} lam_k = tr(T) - 1  -> DIVERGES for the gauge transfer matrix.")
print("  => the product/real-rooted picture is exact but gives no usable bound.")
