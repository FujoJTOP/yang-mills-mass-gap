import numpy as np
print("EST PEAK: 0.6 GB")
print("="*78)
print("R195 (goal P, round 1): Poincare constant C_P(L,beta) for pi ~ exp(beta Sigma)")
print("="*78)
print()
print("  [T] the goal's E (single-link gradient) is NOT the Dirichlet form of T=M_f K M_f.")
print("      the correct object: T is symmetric positive, its gap is Delta=1-lam2/lam1,")
print("      and C_P = 1/(1-lam2/lam1) = 1/(1-exp(-m)).  so C_P and m carry the SAME data.")
print("  => the Poincare formulation is EXACTLY equivalent to (C2); content only if")
print("     C_P can be bounded WITHOUT diagonalising T.")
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
print("  %-8s %-6s %-8s %-14s %-14s %-14s"%("torus","V","beta","m","Delta","C_P"))
for (Lx,Ly) in [(2,2),(2,3)]:
    n,N,Sig,cfgs=setup(Lx,Ly)
    C=cfgs@cfgs.T
    V=Lx*Ly
    for b in (0.5,1.0,1.5):
        K=np.exp(b*C); Mf=np.exp(b*Sig)
        T_=Mf[:,None]*K*Mf[None,:]; T_=(T_+T_.T)/2
        w=np.linalg.eigvalsh(T_); w=np.sort(w)[::-1]
        m=-np.log(w[1]/w[0]); D=1-w[1]/w[0]
        print("  %-8s %-6d %-8.1f %-14.6e %-14.6e %-14.4f"%("%dx%d"%(Lx,Ly),V,b,m,D,1.0/D))
    print()
print("  [T] Delta and m carry identical information (Delta = 1-exp(-m)).")
print("  [T] so 'C_P <= 1/m for all L' IS 'm(L) >= m0 > 0' IS (C2).  no new content.")
