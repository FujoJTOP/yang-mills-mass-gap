import numpy as np
print("EST PEAK: 0.5 GB")
print("="*78)
print("R173 (round 71): is V2 approximable by a SPECTRUM-FREE function ?")
print("="*78)
print()
print("  the nodal cut needs V2.  if V2 ~ f(Sigma) for some spectrum-free f,")
print("  the cut {f>0} would be spectrum-free and could still be the bottleneck.")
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
print("  %-6s %-14s %-14s %-14s %-14s"%("bs","corr(V2,Sigma)","corr(V2,d)","sign agree(Sig)","sign agree(d)"))
for bs in (0.3,0.5,1.0,2.0,4.0):
    K=np.exp(bt*(cfgs@cfgs.T)); Mf=np.exp(bs*Sig)
    T_=Mf[:,None]*K*Mf[None,:]; T_=(T_+T_.T)/2
    w,V=np.linalg.eigh(T_); o=np.argsort(w)[::-1]; V=V[:,o]
    v2=V[:,1]; d=T_.sum(axis=1)
    cS=abs(np.corrcoef(v2,Sig)[0,1]); cd=abs(np.corrcoef(v2,d)[0,1])
    aS=np.mean(np.sign(v2)==np.sign(Sig-np.median(Sig)))
    ad=np.mean(np.sign(v2)==np.sign(d-np.median(d)))
    print("  %-6.1f %-14.6f %-14.6f %-14.6f %-14.6f"%(bs,cS,cd,aS,ad))
print()
print("  => |corr| near 1 would mean V2 is essentially a function of Sigma (or d),")
print("     and the nodal cut would be spectrum-free.")
