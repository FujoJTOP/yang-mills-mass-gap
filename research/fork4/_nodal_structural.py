import numpy as np
print("EST PEAK: 0.6 GB")
print("="*78)
print("R167 (round 64): is Phi_nodal = gap structural or a coincidence ?")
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
def probe(Lx,Ly,bs,bt):
    n,N,Sig,cfgs=setup(Lx,Ly)
    K=np.exp(bt*(cfgs@cfgs.T)); Mf=np.exp(bs*Sig)
    T_=Mf[:,None]*K*Mf[None,:]; T_=(T_+T_.T)/2
    w,V=np.linalg.eigh(T_); o=np.argsort(w)[::-1]; w=w[o]; V=V[:,o]
    lam1=w[0]; pi=V[:,0]**2; pi=pi/pi.sum()
    gap=1-w[1]/w[0]
    W=T_*pi[None,:]/lam1
    S=np.where(V[:,1]>0)[0]
    if len(S)==0 or len(S)==N: return gap,np.nan
    mask=np.zeros(N,bool); mask[S]=True
    mass=pi[S].sum()
    if mass<=1e-15 or mass>=1-1e-15: return gap,np.nan
    phi=W[np.ix_(S,~mask)].sum()/(mass*(1-mass))
    return gap,phi
print("  (2,2): Phi_nodal / gap")
print("  %-8s %-14s %-14s %-14s %-14s"%("bt\\bs","0.3","0.5","1.0","2.0"))
for bt in (0.5,1.0,1.5):
    row=[]
    for bs in (0.3,0.5,1.0,2.0):
        g,p=probe(2,2,bs,bt)
        row.append(p/g if g>0 else np.nan)
    print("  %-8.1f %s"%(bt," ".join("%14.6f"%x for x in row)))
print()
print("  (2,3): Phi_nodal / gap")
print("  %-8s %-14s %-14s %-14s"%("bt\\bs","0.5","1.0","2.0"))
for bt in (0.5,1.0):
    row=[]
    for bs in (0.5,1.0,2.0):
        g,p=probe(2,3,bs,bt)
        row.append(p/g if g>0 else np.nan)
    print("  %-8.1f %s"%(bt," ".join("%14.6f"%x for x in row)))
print()
print("  => a value 1.000000 everywhere means the identity Phi_nodal = gap holds exactly;")
print("     values near but not equal to 1 mean Cheeger is tight but not an identity.")
