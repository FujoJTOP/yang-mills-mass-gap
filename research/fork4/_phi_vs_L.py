import numpy as np
print("EST PEAK: 0.4 GB")
print("="*78)
print("R162c (round 58): does Phi depend on L, and how ?")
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
def analyse(Lx,Ly,bs,bt):
    n,N,Sig,cfgs=setup(Lx,Ly)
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
        k=int(rng.integers(1,min(7,n)))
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
print("  %-8s %-6s %-14s %-16s %-16s %-14s"%("torus","V","m","gap","Phi","Phi^2/2 <= gap?"))
for (Lx,Ly) in [(2,2),(2,3)]:
    for bs in (1.0,4.0):
        m,g,phi=analyse(Lx,Ly,bs,1.0)
        ok=(phi*phi/2 <= g+1e-18) and (g <= 2*phi+1e-18)
        print("  %-8s %-6d %-14.6f %-16.6e %-16.6e %-14s"%("%dx%d"%(Lx,Ly),Lx*Ly,m,g,phi,"YES" if ok else "NO"))
print()
print("  => the L-dependence of Phi decides whether the Cheeger lower bound m>=Phi^2/2")
print("     survives the infinite-volume limit.")
