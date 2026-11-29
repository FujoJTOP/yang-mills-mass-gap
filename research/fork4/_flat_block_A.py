import numpy as np
print("EST PEAK: 0.4 GB")
print("="*78)
print("R196 (goal P, round 2): the flat-block effective operator")
print("="*78)
print()
print("  [T] P_flat T P_flat = e^{16 beta} I + e^{12 beta} A + O(e^{8 beta}),")
print("      where A is the adjacency of the flat sector at Hamming distance 2.")
print("  [T] if A's top eigenvalue is DEGENERATE, the e^{12 beta} term does not lift it,")
print("      and the lifting comes from e^{8 beta} -> d=8.  if A's top is simple, d=4.")
print()
def setup(Lx,Ly):
    links=[(x,y,mu) for x in range(Lx) for y in range(Ly) for mu in (0,1)]
    idx={l:i for i,l in enumerate(links)}; n=len(links); N=2**n
    Sig=np.zeros(N); base=np.arange(N,dtype=np.int32)
    for x in range(Lx):
        for y in range(Ly):
            a=idx[(x,y,0)]; b=idx[((x+1)%Lx,y,1)]; c=idx[(x,(y+1)%Ly,0)]; d=idx[(x,y,1)]
            mask=np.int32((1<<a)|(1<<b)|(1<<c)|(1<<d))
            Sig += (1.0-2.0*(np.bitwise_count(base&mask)&1))
    del base
    cfgs=((np.arange(N)[:,None]>>np.arange(n)[None,:])&1).astype(float)*2-1
    return n,N,Sig,cfgs
for (Lx,Ly) in [(2,2),(2,3)]:
    n,N,Sig,cfgs=setup(Lx,Ly)
    if N>4096: continue
    Np=float(Sig.max())
    F=np.where(np.isclose(Sig,Np))[0]
    nf=len(F)
    cf=cfgs[F]
    C=cf@cf.T
    A=np.isclose(C,n-4).astype(float)     # Hamming distance 2 within the flat sector
    np.fill_diagonal(A,0.0)
    mu=np.linalg.eigvalsh(A); mu=np.sort(mu)[::-1]
    print("  (%d,%d): |flat|=%d"%(Lx,Ly,nf))
    print("    A: degree = %d (each flat config has how many distance-2 flat neighbours)"%int(A.sum(axis=1)[0]))
    print("    top eigenvalues of A: %s"%np.round(mu[:6],6))
    print("    degeneracy of the top: %d"%(int(np.sum(np.isclose(mu,mu[0])))))
    print("    => if degenerate, the e^{12b} term does NOT split -> next order e^{8b} -> d=8")
    print()
