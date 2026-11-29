import numpy as np
print("EST PEAK: 0.05 GB")
print("="*78)
print("R161b (round 57): Cheeger conductance WITH the correct pi-weighting")
print("="*78)
print()
print("  Phi = min_S  [ sum_{l in S, m not in S} T(l,m) pi(l) ] / [ pi(S)(1-pi(S)) ]")
print("  where pi is the stationary measure of the normalised kernel: pi = Perron vector.")
print()
print("  taking S = {vacuum} gives Phi = T(vac,out)/(1-pi(vac)), which is NOT exponentially")
print("  small because T(vac,.) is a full row.  so the naive flip cost is the WRONG scale.")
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
n,N,Sig,cfgs=setup(2,2)
def gap_and_phi(bs,bt):
    K=np.exp(bt*(cfgs@cfgs.T)); Mf=np.exp(bs*Sig)
    T=Mf[:,None]*K*Mf[None,:]; T=(T+T.T)/2
    w,V=np.linalg.eigh(T); o=np.argsort(w)[::-1]; w=w[o]; V=V[:,o]
    lam1=w[0]; pi=V[:,0]**2; pi=pi/pi.sum()
    m=-np.log(w[1]/w[0])
    # symmetric reversible chain P(l,m) = T(l,m) pi(m) / lam1   (detailed balance)
    P=T*pi[None,:]/lam1
    best=1e9; bestS=None
    # scan cuts by Sigma threshold and by a few random coordinate cuts
    cuts=[]
    for thr in sorted(set(Sig.tolist())):
        S=np.where(Sig<=thr)[0]
        if 0<len(S)<N: cuts.append(S)
    rng=np.random.default_rng(11)
    for _ in range(60):
        k=rng.integers(1,5)
        S=np.where(np.sum(cfgs[:,:k],axis=1)<=-2)[0]
        if 0<len(S)<N: cuts.append(S)
    for S in cuts:
        mask=np.zeros(N,bool); mask[S]=True
        mass=pi[S].sum()
        if mass<=0 or mass>=1: continue
        flow=P[np.ix_(S,~mask)].sum()*mass   # sum_{l in S} pi(l) sum_{m not in S} P(l,m)
        val=flow/(mass*(1-mass))
        if val<best: best=val; bestS=S
    return m,1-w[1]/w[0],best
print("  %-6s %-14s %-16s %-16s %-14s"%("bs","m","1-lam2/lam1","Phi (weighted)","Phi vs 1-lam2/l1"))
for bs in (0.3,0.5,1.0,2.0,4.0):
    m,g,phi=gap_and_phi(bs,1.0)
    print("  %-6.1f %-14.6f %-16.6e %-16.6e %-14.4f"%(bs,m,g,phi,phi/max(g,1e-300)))
print()
print("  Cheeger says  Phi^2/2 <= 1-lam2/lam1 <= 2 Phi.")
print("  => Phi should be comparable to 1-lam2/lam1, i.e. the last column should be O(1).")
