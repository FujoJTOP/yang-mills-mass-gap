import numpy as np
print("EST PEAK: 0.5 GB")
print("="*78)
print("R193 (round 5): SELF-CHECK of the exit-level formula")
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
for (Lx,Ly) in [(2,2),(2,3)]:
    n,N,Sig,cfgs=setup(Lx,Ly)
    if N>4096: continue
    Np=float(Sig.max())
    flats=np.where(np.isclose(Sig,Np))[0]
    print("  === (%d,%d): N_p=%.0f, |flat|=%d, lam1=N+2N_p=%.0f ==="%(Lx,Ly,Np,len(flats),n+2*Np))
    l=flats[0]
    # Hamming distances and M for all m
    hd=((cfgs!=cfgs[l]).sum(axis=1))
    Mrow=Sig[l]+Sig+(cfgs@cfgs[l])
    # levels with l flat, m NON-flat
    nonflat=~np.isclose(Sig,Np)
    print("      max M over m NON-flat : %.2f   (at h=%s)"%(Mrow[nonflat].max(),sorted(set(hd[nonflat & (Mrow>=Mrow[nonflat].max()-1e-9)].tolist()))))
    print("      => naive d = lam1 - that = %.2f"%(n+2*Np-Mrow[nonflat].max()))
    # also: max M over m non-flat at h=1
    h1=nonflat & (hd==1)
    if h1.any():
        print("      max M over m NON-flat with h=1 : %.2f  => d = %.2f"%(Mrow[h1].max(),n+2*Np-Mrow[h1].max()))
    # and the max M over OFF-DIAGONAL (both flat or not), excluding diagonal
    off=np.arange(N)!=l
    print("      max M over m != l (any) : %.2f  => naive d = %.2f"%(Mrow[off].max(),n+2*Np-Mrow[off].max()))
    print()
print("  => if the h=1 non-flat level gives a SMALLER d than the measured 8,")
print("     the 'exit level' formula is NOT principled -- it must be demoted to [C].")
