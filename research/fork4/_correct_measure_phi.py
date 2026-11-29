import numpy as np
print("EST PEAK: 0.5 GB")
print("="*78)
print("R172 (round 70): recompute Phi with the CORRECT measure pi ~ d = T*1")
print("="*78)
print()
print("  Phi_S = sum_{l in S, m notin S} T(l,m) / [ d(S) (1 - d(S)/D) ] ,  D = sum_l d(l)")
print("  Cheeger applies to P = D^{-1}T whose gap we computed in R171.")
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
def analyse(Lx,Ly,bs,bt):
    n,N,Sig,cfgs=setup(Lx,Ly)
    K=np.exp(bt*(cfgs@cfgs.T)); Mf=np.exp(bs*Sig)
    T_=Mf[:,None]*K*Mf[None,:]; T_=(T_+T_.T)/2
    # gap of T and of P
    w=np.linalg.eigvalsh(T_); w=np.sort(w)[::-1]
    gapT=1-w[1]/w[0]
    d=T_.sum(axis=1); D=d.sum()
    P=T_/d[:,None]
    wp=np.linalg.eigvals(P).real; wp=np.sort(wp)[::-1]
    gapP=1-wp[1]/wp[0]
    # conductance with pi ~ d
    def phi(S):
        mask=np.zeros(N,bool); mask[S]=True
        dS=d[S].sum(); mass=dS/D
        if mass<=1e-15 or mass>=1-1e-15: return np.nan
        num=T_[np.ix_(S,~mask)].sum()
        return num/(dS*(1-mass))
    # (a) Sigma-threshold cuts
    pgeo=1e9
    for thr in sorted(set(Sig.tolist())):
        S=np.where(Sig<=thr)[0]
        if 0<len(S)<N:
            v=phi(S)
            if v==v: pgeo=min(pgeo,v)
    # (b) nodal cut of V2 (spectrum-dependent)
    wv,V=np.linalg.eigh(T_); o=np.argsort(wv)[::-1]; V=V[:,o]
    Sn=np.where(V[:,1]>0)[0]
    pnod=phi(Sn) if 0<len(Sn)<N else np.nan
    return gapT,gapP,pgeo,pnod
print("  %-8s %-6s %-14s %-14s %-16s %-16s %-14s"%("torus","bs","gap(T)","gap(P)","Phi(geo)","Phi(nodal)","gapP<=2min?"))
for (Lx,Ly) in [(2,2),(2,3)]:
    for bs in (0.5,1.0,2.0,4.0):
        gT,gP,pg,pn=analyse(Lx,Ly,bs,1.0)
        best=np.nanmin([pg,pn])
        ok = gP <= 2*best+1e-18
        print("  %-8s %-6.1f %-14.6e %-14.6e %-16.6e %-16.6e %-14s"%(
            "%dx%d"%(Lx,Ly),bs,gT,gP,pg,pn,"YES" if ok else "NO"))
    print()
print("  => with the CORRECT measure, does Cheeger hold (gap(P) <= 2*minPhi) ?")
print("     and is the geometric cut already optimal (i.e. spectrum-free) ?")
