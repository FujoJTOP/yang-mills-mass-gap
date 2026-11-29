import numpy as np
print("EST PEAK: 1.8 GB")
print("="*78)
print("R192 (round 3): does  m ~ exp(-beta*(lam1_trop - exit_level))  hold for other L ?")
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
    if N>4096:
        print("  (%d,%d): N=%d too big, skip"%(Lx,Ly,N)); continue
    C=cfgs@cfgs.T; M=Sig[:,None]+Sig[None,:]+C
    lam1=M.max()
    print("  === (%d,%d) : %d links, %d configs ==="%(Lx,Ly,n,N))
    print("      Sigma range: %s"%sorted(set(np.round(Sig,6).tolist()))[:6])
    print("      lam1_trop = max M = %.2f"%lam1)
    lev={}
    for v in M.ravel():
        lev[round(float(v),6)]=lev.get(round(float(v),6),0)+1
    print("      level structure (top):")
    for v in sorted(lev,reverse=True)[:6]:
        print("        M = %6.2f   multiplicity %d"%(v,lev[v]))
    print()
    print("      measured m(beta):")
    prev=None
    for b in (1.0,2.0,3.0):
        T_=np.exp(b*M)
        w=np.linalg.eigvalsh(T_); w=np.sort(w)[::-1]
        m=-np.log(w[1]/w[0])
        print("        beta=%.1f  m=%.6e   -ln m = %.4f"%(b,m,-np.log(m)))
    print()
