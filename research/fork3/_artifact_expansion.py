import numpy as np, itertools
print("EST PEAK: 0.02 GB")
def phat2(p): return np.sum(4.0*np.sin(p/2.0)**2)
def sq(p): return np.sum(p**2)
def q4(p): return np.sum(p**4)
def q6(p): return np.sum(p**6)
print("=== EXACT: free Wilson action quadratic form, a=1 ===")
print("  phat^2(p) = sum_mu 4 sin^2(p_mu/2) = |p|^2 - (1/12) sum p_mu^4 + (1/360) sum p_mu^6 - ...")
print()
print("  ratio (phat^2-|p|^2)/(-(1/12)sum p^4)  -> 1:")
for pm in [1e-1,5e-2,1e-2,5e-3,1e-3]:
    p=np.array([pm,0.0,0.0,0.0]); print("    |p|=%-8.4f  ratio = %.12f"%(pm,(phat2(p)-sq(p))/(-q4(p)/12.0)))
print("  next-order ratio -> 1:")
for pm in [3e-1,1.5e-1,5e-2,1e-2]:
    p=np.array([pm,0.0,0.0,0.0]); print("    |p|=%-8.4f  ratio = %.12f"%(pm,(phat2(p)-sq(p)+q4(p)/12.0)/(q6(p)/360.0)))
print()
print("=== artifact operator is H_4-invariant but O(4)-BREAKING ===")
P1=np.array([1.0,1.0,0.0,0.0]); P2=np.full(4,np.sqrt(0.5))
print("  |P1|^2 = %.10f   |P2|^2 = %.10f   (EQUAL)"%(sq(P1),sq(P2)))
print("  sum P1^4 = %.10f   sum P2^4 = %.10f   (DIFFERENT)"%(q4(P1),q4(P2)))
a1=phat2(P1)-sq(P1); a2=phat2(P2)-sq(P2)
print("  artifact at P1 = %+.10f"%a1)
print("  artifact at P2 = %+.10f"%a2)
print("  ratio = %.10f   (O(4) would force 1)"%(a1/a2))
print()
print("=== H_4 invariance of sum p_mu^4 (all 384 elements) ===")
k=np.array([0.7,0.3,0.1,0.5]); ok=True
for perm in itertools.permutations(range(4)):
    for sg in itertools.product([1,-1],repeat=4):
        q=np.array([sg[j]*k[perm[j]] for j in range(4)])
        if abs(q4(q)-q4(k))>1e-12: ok=False
print("  invariant under all 384 elements of H_4 :", ok)
print()
print("=== the same operator appeared in the R2 counterexample (omega^2 had (lambda/m^2) sum k_i^4) ===")
print()
print("=> artifact = -(a^2/12) sum_mu p_mu^4 : dimension 6, H_4-invariant, O(4)-breaking")
print("   => (A-art) power  theta = 2  (leading), confirmed numerically")
