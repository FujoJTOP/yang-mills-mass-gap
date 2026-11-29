import numpy as np
print("EST PEAK: 0.05 GB")
print("="*78)
print("R175 (round 2): retreat A registered -- try S = TRANSLATION (momentum sectors)")
print("="*78)
print()
print("  global flip l -> -l : [T,S]=0 EXACT but V1,V2 are BOTH even  => no sector gap.")
print("  next candidate: translations.  T is built from a translation-invariant kernel,")
print("  so T commutes with translations and the spectrum splits by lattice momentum.")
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
    return n,N,Sig,cfgs,idx
n,N,Sig,cfgs,idx=setup(2,2)
def trans_perm(Lx,Ly,dx,dy):
    # maps a link (x,y,mu) -> (x+dx mod Lx, y+dy mod Ly, mu)  => a permutation of sites of the
    # CONFIGURATION space, induced on each link bit.
    bit=(np.arange(n)[None,:]>>np.arange(n)[None,:])  # placeholder
    links=[(x,y,mu) for x in range(Lx) for y in range(Ly) for mu in (0,1)]
    perm=[0]*N
    for m in range(N):
        bits=[(m>>i)&1 for i in range(n)]
        new=[0]*n
        for i,(x,y,mu) in enumerate(links):
            j=idx[((x+dx)%Lx,(y+dy)%Ly,mu)]
            new[j]=bits[i]
        mm=0
        for i in range(n):
            if new[i]: mm|=(1<<i)
        perm[m]=mm
    return np.array(perm)
bt=1.0; bs=1.3
K=np.exp(bt*(cfgs@cfgs.T)); Mf=np.exp(bs*Sig)
T_=Mf[:,None]*K*Mf[None,:]; T_=(T_+T_.T)/2
print("  %-10s %-16s %-10s"%("shift","||[T,Tx]||/||T||","note"))
for (dx,dy) in [(1,0),(0,1)]:
    perm=trans_perm(2,2,dx,dy)
    Sop=np.zeros((N,N))
    for m in range(N): Sop[perm[m],m]=1.0
    rel=np.linalg.norm(T_@Sop-Sop@T_)/np.linalg.norm(T_)
    print("  %-10s %-16.3e %-10s"%("(%d,%d)"%(dx,dy),rel,"commutes" if rel<1e-12 else "NO"))
print()
print("  === momentum of V1..V5 ===")
def momentum(v,Lx,Ly):
    tot=[]
    for (dx,dy) in [(1,0),(0,1)]:
        perm=trans_perm(Lx,Ly,dx,dy)
        # eigenvalue of the translation on v : <v|S v>
        ev=np.dot(v,v[perm])
        tot.append(ev)
    return tot
w,V=np.linalg.eigh(T_); o=np.argsort(w)[::-1]; w=w[o]; V=V[:,o]
for k in range(5):
    ph=momentum(V[:,k],2,2)
    print("  k=%d  lambda=%.6e  <T_x>=%+.6f  <T_y>=%+.6f"%(k,w[k],ph[0],ph[1]))
print()
print("  => <T_x> = +1 means zero momentum; -1 means momentum pi (on a 2-site torus only")
print("     0 and pi exist).  if V2 has <T> = -1, the gap IS a momentum-sector gap.")
