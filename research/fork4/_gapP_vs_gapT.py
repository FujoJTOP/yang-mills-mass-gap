import numpy as np
print("EST PEAK: 0.05 GB")
print("="*78)
print("R171 (round 69): Cheeger constrains gap(P), not gap(T)")
print("="*78)
print()
print("  for a symmetric nonnegative T the reversible chain is P = D^{-1} T , d = T 1.")
print("  P is similar to D^{-1/2} T D^{-1/2}, so spec(P) != spec(T) in general.")
print("  (I3f) needs gap(T).  Cheeger gives gap(P).  they are DIFFERENT operators.")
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
n,N,Sig,cfgs=setup(2,2); bt=1.0
print("  %-6s %-16s %-16s %-16s %-14s"%("bs","gap(T)","gap(P)","ratio","equal?"))
for bs in (0.3,0.5,1.0,2.0,4.0):
    K=np.exp(bt*(cfgs@cfgs.T)); Mf=np.exp(bs*Sig)
    T_=Mf[:,None]*K*Mf[None,:]; T_=(T_+T_.T)/2
    w=np.linalg.eigvalsh(T_); w=np.sort(w)[::-1]
    gapT=1-w[1]/w[0]
    d=T_.sum(axis=1)
    P=T_/d[:,None]
    wp=np.linalg.eigvals(P).real; wp=np.sort(wp)[::-1]
    gapP=1-wp[1]/wp[0]
    print("  %-6.1f %-16.6e %-16.6e %-16.6f %-14s"%(bs,gapT,gapP,gapP/gapT,"YES" if abs(gapP-gapT)<1e-9*gapT else "NO"))
print()
print("  === also: is the symmetric similar form any better ? ===")
print("  gap of D^{-1/2} T D^{-1/2} equals gap(P) exactly (same spectrum).")
print("  so no: the conductance route is stuck with gap(P).")
