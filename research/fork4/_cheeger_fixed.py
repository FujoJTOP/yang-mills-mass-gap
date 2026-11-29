import numpy as np
print("EST PEAK: 0.05 GB")
print("="*78)
print("R162 (round 58): Cheeger must hold -- so the 10^6 gap was a bug")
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
n,N,Sig,cfgs=setup(2,2)
def analyse(bs,bt):
    K=np.exp(bt*(cfgs@cfgs.T)); Mf=np.exp(bs*Sig)
    T=Mf[:,None]*K*Mf[None,:]; T=(T+T.T)/2
    w,V=np.linalg.eigh(T); o=np.argsort(w)[::-1]; w=w[o]; V=V[:,o]
    lam1=w[0]; pi=V[:,0]**2; pi=pi/pi.sum()
    m=-np.log(w[1]/w[0]); gap=1-w[1]/w[0]
    # reversible chain P(l,m) = T(l,m) pi(m)/lam1
    # conductance numerator:  sum_{l in S, m not in S} T(l,m) pi(l) pi(m) / lam1
    W=T*np.outer(pi,pi)/lam1
    best=1e9
    cuts=[]
    for thr in sorted(set(Sig.tolist())):
        S=np.where(Sig<=thr)[0]
        if 0<len(S)<N: cuts.append(S)
    rng=np.random.default_rng(11)
    for _ in range(200):
        k=int(rng.integers(1,6))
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
print("  %-6s %-14s %-16s %-16s %-14s %-14s"%("bs","m","1-lam2/lam1","Phi","2*Phi/gap","Cheeger holds"))
for bs in (0.3,0.5,1.0,2.0,4.0):
    m,g,phi=analyse(bs,1.0)
    print("  %-6.1f %-14.6f %-16.6e %-16.6e %-14.4e %-14s"%(
        bs,m,g,phi,2*phi/g,"YES" if g<=2*phi+1e-18 else "NO (Phi too small)"))
print()
print("  => if the last column is YES everywhere, Cheeger holds and the scan found a")
print("     valid cut.  the previous round's 10^6 'gap' was the *mass bug.")
