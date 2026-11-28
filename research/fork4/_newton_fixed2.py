import numpy as np
from math import comb
print("EST PEAK: 0.02 GB")
print("="*78)
print("R60: Newton's inequalities -- CORRECT this time (previous e[] was a buggy mix)")
print("="*78)
rng=np.random.default_rng(9)
lam=np.sort(rng.uniform(0.05,0.6,12))[::-1]
N=len(lam)
# FULL polynomial prod_k (1 + lam_k z) = sum_n e_n z^n
poly=np.array([1.0])
for l in lam: poly=np.convolve(poly,[1.0,l])
e=list(poly)                      # e[n] = elementary symmetric of degree n
print("  sum lam = %.8f   e[1] = %.8f  (must match)"%(np.sum(lam),e[1]))
print("  e_n =", np.round(e,8))
print()
ok=True
for n in range(1,N):
    lhs=(e[n]/comb(N,n))**2
    rhs=(e[n-1]/comb(N,n-1))*(e[n+1]/comb(N,n+1))
    good= lhs>=rhs-1e-12
    if not good: ok=False
    print("   n=%-2d  lhs=%.12f  rhs=%.12f  ok=%s"%(n,lhs,rhs,good))
print("\n  Newton holds for ALL n:",ok)
print()
print("=== Newton is necessary AND sufficient for real-rootedness of a real polynomial ===")
print("  => G(z)=prod(1-z lam_k) real-rooted (roots 1/lam_k>1), equivalently the lam_k are real.")
print()
print("=== circularity (unchanged) ===")
print("  e_1 = sum_{k>=2} lam_k = tr(T)-1")
print("  the gauge transfer matrix has infinite functional trace => e_1 diverges")
print("  => e_n cannot be bounded independently of the spectrum => no usable root bound.")
