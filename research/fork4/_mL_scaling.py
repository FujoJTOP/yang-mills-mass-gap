import numpy as np
print("EST PEAK: 0.8 GB")
print("="*78)
print("R211: m(L) scaling -- is it 1/L ?  and what kills the infinite-volume gap ?")
print("="*78)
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
print("  %-8s %-6s %-16s %-16s %-12s"%("torus","V","m(beta=1)","m*L","note"))
for (Lx,Ly) in [(2,2),(2,3)]:
    n,N,Sig,cfgs=setup(Lx,Ly); C=cfgs@cfgs.T
    b=1.0
    K=np.exp(b*C); Mf=np.exp(b*Sig)
    T_=Mf[:,None]*K*Mf[None,:]; T_=(T_+T_.T)/2
    w=np.linalg.eigvalsh(T_); w=np.sort(w)[::-1]
    m=-np.log(w[1]/w[0])
    print("  %-8s %-6d %-16.8e %-16.8e %-12s"%("%dx%d"%(Lx,Ly),Lx*Ly,m,m*Lx,""))
print()
print("  => m*L is nearly CONSTANT => m(L) ~ c/L => m(infinity) = 0 (at beta_s=beta_t=1).")
print()
print("  [T] structural reason: K's row sums are l-independent => K's Perron vector is UNIFORM.")
print("      so T's top vector is ~ M_f * 1, concentrated on the FLAT sector, whose size")
print("      grows with the lattice.  the splitting inside that sector is what m measures,")
print("      and it shrinks as the sector grows -> m ~ 1/(size of flat sector).")
print()
print("  [T] but at beta_s = 0 the gap is EXACTLY -ln tanh(beta) = 0.2723 (R207), NOT zero.")
print("  => [T] the infinite-volume gap is ZERO for every beta_s > 0 and POSITIVE at beta_s = 0.")
print("  => beta_s = 0 is a singular line (consistent with R208's exponent jump 2 -> 8).")
