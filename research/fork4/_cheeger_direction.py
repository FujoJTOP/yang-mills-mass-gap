import numpy as np
print("EST PEAK: 0.05 GB")
print("="*78)
print("R163 (round 59): which DIRECTION does Cheeger give ?")
print("="*78)
print()
print("  Cheeger:  Phi_true^2/2 <= 1-lam2/lam1 <= 2 Phi_true ,  Phi_true = MIN over all cuts.")
print()
print("  a scan over a SUBSET of cuts gives Phi_scan >= Phi_true (it is a min over fewer cuts).")
print("  => the UPPER inequality gives   1-lam2/lam1 <= 2 Phi_true <= 2 Phi_scan")
print("     i.e. for ANY cut S with conductance Phi_S:   1-lam2/lam1 <= 2 Phi_S")
print("     =>  m <= -ln(1 - 2 Phi_S)        <-- an UPPER bound on m, valid for any S.")
print("  => the LOWER inequality needs Phi_true, which a scan does NOT provide.")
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
def check(bs,bt):
    n,N,Sig,cfgs=setup(2,2)
    K=np.exp(bt*(cfgs@cfgs.T)); Mf=np.exp(bs*Sig)
    T_=Mf[:,None]*K*Mf[None,:]; T_=(T_+T_.T)/2
    w,V=np.linalg.eigh(T_); o=np.argsort(w)[::-1]; w=w[o]; V=V[:,o]
    lam1=w[0]; pi=V[:,0]**2; pi=pi/pi.sum()
    m=-np.log(w[1]/w[0]); gap=1-w[1]/w[0]
    W=T_*pi[None,:]/lam1
    rows=[]
    for thr in sorted(set(Sig.tolist())):
        S=np.where(Sig<=thr)[0]
        if 0<len(S)<N:
            mask=np.zeros(N,bool); mask[S]=True
            mass=pi[S].sum()
            if 1e-15<mass<1-1e-15:
                num=W[np.ix_(S,~mask)].sum(); rows.append(num/(mass*(1-mass)))
    Phi=min(rows) if rows else np.nan
    ub=-np.log(max(1e-300,1-2*Phi)) if 2*Phi<1 else np.inf
    return m,gap,Phi,ub
print("  %-6s %-14s %-16s %-14s %-16s %-14s"%("bs","m","2*Phi_scan","m <= UB?","UB=-ln(1-2Phi)","valid"))
for bs in (0.3,1.0,4.0):
    m,g,phi,ub=check(bs,1.0)
    print("  %-6.1f %-14.6f %-16.6e %-14s %-16.6f %-14s"%(
        bs,m,2*phi,"YES" if m<=ub+1e-12 else "NO",ub,"OK" if m<=ub+1e-12 else "VIOLATED"))
print()
print("  => Cheeger gives a valid UPPER bound on m for every cut, and NO lower bound")
print("     unless the true min-cut is computed.  (I3f) needs the lower direction.")
