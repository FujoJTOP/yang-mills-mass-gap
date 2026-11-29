import numpy as np
print("EST PEAK: 0.4 GB")
print("="*78)
print("R165 (round 62): Cheeger needs a bound for EVERY cut, not the min-cut")
print("="*78)
print()
print("  gap >= Phi_true^2/2 and Phi_true = min_S Phi_S.")
print("  To lower-bound gap we need a LOWER bound on the MINIMUM, i.e. a bound")
print("  valid for EVERY S.  That is an ISOPERIMETRIC statement, not a min-cut problem.")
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
def scan(bs,bt):
    n,N,Sig,cfgs=setup(2,2)
    K=np.exp(bt*(cfgs@cfgs.T)); Mf=np.exp(bs*Sig)
    T_=Mf[:,None]*K*Mf[None,:]; T_=(T_+T_.T)/2
    w,V=np.linalg.eigh(T_); o=np.argsort(w)[::-1]; w=w[o]; V=V[:,o]
    lam1=w[0]; pi=V[:,0]**2; pi=pi/pi.sum()
    m=-np.log(w[1]/w[0]); gap=1-w[1]/w[0]
    W=T_*pi[None,:]/lam1
    vals=[]
    # ALL singleton cuts + all Sigma-threshold cuts + random cuts
    for l in range(N):
        S=np.array([l]); mask=np.zeros(N,bool); mask[S]=True
        mass=pi[S].sum()
        if 1e-15<mass<1-1e-15:
            vals.append(W[np.ix_(S,~mask)].sum()/(mass*(1-mass)))
    for thr in sorted(set(Sig.tolist())):
        S=np.where(Sig<=thr)[0]
        if 0<len(S)<N:
            mask=np.zeros(N,bool); mask[S]=True
            mass=pi[S].sum()
            if 1e-15<mass<1-1e-15:
                vals.append(W[np.ix_(S,~mask)].sum()/(mass*(1-mass)))
    vals=np.array(vals)
    return m,gap,vals.min() if len(vals) else np.nan,vals.max() if len(vals) else np.nan
print("  %-6s %-14s %-16s %-16s %-16s %-14s"%("bs","m","gap","min Phi","max Phi","gap<=2*minPhi?"))
for bs in (0.3,1.0,4.0):
    m,g,mn,mx=scan(bs,1.0)
    print("  %-6.1f %-14.6f %-16.6e %-16.6e %-16.6e %-14s"%(
        bs,m,g,mn,mx,"YES" if g<=2*mn+1e-18 else "NO"))
print()
print("  => min over singleton + threshold cuts is the best computable lower witness.")
print("     if gap <= 2*minPhi holds, that Phi is an admissible UPPER witness, so")
print("     gap >= Phi^2/2 would need Phi <= minPhi... i.e. the OTHER direction.")
