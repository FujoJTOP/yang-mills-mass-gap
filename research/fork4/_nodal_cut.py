import numpy as np
print("EST PEAK: 0.5 GB")
print("="*78)
print("R166 (round 63): the nodal cut of V2 -- the principled bottleneck candidate")
print("="*78)
print()
print("  for a reversible chain, the bottleneck cut is ~ the nodal set of V2.")
print("  candidate: S* = { l : V2(l) > 0 }  (and also V2 < 0, and V1*V2 signs).")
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
def phi_of(W,pi,S,N):
    mask=np.zeros(N,bool); mask[S]=True
    mass=pi[S].sum()
    if mass<=1e-15 or mass>=1-1e-15: return np.nan
    return W[np.ix_(S,~mask)].sum()/(mass*(1-mass))
print("  %-6s %-14s %-16s %-16s %-16s %-16s"%("bs","m","gap","Phi(nodal V2>0)","Phi(Sigma thr)","ratio nodal/geo"))
for bs in (0.3,0.5,1.0,2.0,4.0):
    n,N,Sig,cfgs=setup(2,2)
    bt=1.0
    K=np.exp(bt*(cfgs@cfgs.T)); Mf=np.exp(bs*Sig)
    T_=Mf[:,None]*K*Mf[None,:]; T_=(T_+T_.T)/2
    w,V=np.linalg.eigh(T_); o=np.argsort(w)[::-1]; w=w[o]; V=V[:,o]
    lam1=w[0]; pi=V[:,0]**2; pi=pi/pi.sum()
    m=-np.log(w[1]/w[0]); gap=1-w[1]/w[0]
    W=T_*pi[None,:]/lam1
    S_nod=np.where(V[:,1]>0)[0]
    pn=phi_of(W,pi,S_nod,N)
    # geometric: best over Sigma thresholds
    pg=1e9
    for thr in sorted(set(Sig.tolist())):
        S=np.where(Sig<=thr)[0]
        if 0<len(S)<N:
            v=phi_of(W,pi,S,N)
            if v==v: pg=min(pg,v)
    print("  %-6.1f %-14.6f %-16.6e %-16.6e %-16.6e %-16.4f"%(
        bs,m,gap,pn,pg,(pn/pg if pg>0 else np.nan)))
print()
print("  => if the nodal cut gives a MUCH smaller Phi that DECREASES with bs,")
print("     it is the true bottleneck and the Cheeger route is alive.")
