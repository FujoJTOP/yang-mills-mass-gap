import numpy as np
print("EST PEAK: 0.05 GB")
print("="*78)
print("R162b (round 58): Cheeger with the CORRECT reversible chain")
print("="*78)
print()
print("  P(l,m) = T(l,m) pi(m) / (lam1 pi(l))   so that sum_m P(l,m) = 1.")
print("  numerator = sum_{l in S, m not in S} pi(l) P(l,m)")
print("            = sum_{l in S, m not in S} T(l,m) pi(m) / lam1")
print("  (ONE factor of pi, not two -- that was the bug.)")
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
def analyse(bs,bt):
    K=np.exp(bt*(cfgs@cfgs.T)); Mf=np.exp(bs*Sig)
    T_=Mf[:,None]*K*Mf[None,:]; T_=(T_+T_.T)/2
    w,V=np.linalg.eigh(T_); o=np.argsort(w)[::-1]; w=w[o]; V=V[:,o]
    lam1=w[0]; pi=V[:,0]**2; pi=pi/pi.sum()
    m=-np.log(w[1]/w[0]); gap=1-w[1]/w[0]
    W=T_*pi[None,:]/lam1
    best=1e9
    cuts=[]
    for thr in sorted(set(Sig.tolist())):
        S=np.where(Sig<=thr)[0]
        if 0<len(S)<N: cuts.append(S)
    rng=np.random.default_rng(11)
    for _ in range(300):
        k=int(rng.integers(1,7))
        S=np.where(np.sum(cfgs[:,:k],axis=1)<=-(k-1))[0]
        if 0<len(S)<N: cuts.append(S)
    for S in cuts:
        mask=np.zeros(N,bool); mask[S]=True
        mass=pi[S].sum()
        if mass<=1e-15 or mass>=1-1e-15: continue
        num=W[np.ix_(S,~mask)].sum()
        val=num/(mass*(1-mass))
        if val<best: best=val
    return m,gap,best
print("  %-6s %-14s %-16s %-16s %-14s %-14s"%("bs","m","1-lam2/lam1","Phi","2*Phi/gap","Cheeger"))
for bs in (0.3,0.5,1.0,2.0,4.0):
    m,g,phi=analyse(bs,1.0)
    ok = g <= 2*phi+1e-18
    print("  %-6.1f %-14.6f %-16.6e %-16.6e %-14.4e %-14s"%(bs,m,g,phi,2*phi/g,"YES" if ok else "NO"))
print()
print("  if Cheeger now holds, the scan is consistent and Phi is a valid upper witness.")
