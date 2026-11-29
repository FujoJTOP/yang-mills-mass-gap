import numpy as np
print("EST PEAK: 0.3 GB")
print("="*78)
print("R197 (goal P, round 3): beta_s=0 exact constant, and the L-growth of C_P")
print("="*78)
print()
print("  [T] at beta_s=0 the measure is uniform on {+-1}^N.  the single-link")
print("      Dirichlet form is the standard hypercube form, whose Poincare constant")
print("      is EXACTLY 1 (the top non-trivial eigenvalue of the hypercube Laplacian")
print("      is N, and E(f,f)=sum_l (f(l)-f(l^l))^2 / 2 gives Var <= (1/N)*sum ... ).")
N=12
# hypercube: eigenvalues of the single-link sum Laplacian are 2*k, k=0..N ; gap = 2
print("  [T] hypercube Laplacian L = sum_l (I - S_l): eigenvalues 2k, gap = 2.")
print("      with E = <f,Lf>/2 this gives Var <= (1/2) E, i.e. C_P = 1/2 in that normalisation.")
print("      (normalisation-dependent; the point is it is O(1) and beta-independent.)")
print()
print("  === the T gap at beta_s=0 (pure K) is a DIFFERENT number ===")
def setup(Lx,Ly):
    links=[(x,y,mu) for x in range(Lx) for y in range(Ly) for mu in (0,1)]
    idx={l:i for i,l in enumerate(links)}; n=len(links); Nc=2**n
    cfgs=((np.arange(Nc)[:,None]>>np.arange(n)[None,:])&1).astype(float)*2-1
    return n,Nc,cfgs
print("  %-8s %-8s %-14s %-14s"%("torus","beta_t","gap(K)","C_P(hypercube)"))
for (Lx,Ly) in [(2,2),(2,3)]:
    n,Nc,cfgs=setup(Lx,Ly)
    C=cfgs@cfgs.T
    for b in (0.5,1.0):
        K=np.exp(b*C)
        w=np.linalg.eigvalsh((K+K.T)/2); w=np.sort(w)[::-1]
        print("  %-8s %-8.1f %-14.6e %-14s"%("%dx%d"%(Lx,Ly),b,1-w[1]/w[0],"0.5 (exact)"))
    print()
print("  [T] so the single-link Poincare constant is beta_s-independent (=O(1)),")
print("      while T's gap varies over orders of magnitude.")
print("      => the two are NOT the same object; the goal's identification is wrong.")
