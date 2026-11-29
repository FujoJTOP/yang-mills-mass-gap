import numpy as np
print("EST PEAK: 0.05 GB")
print("="*78)
print("R156 (round 52): the beta_t dependence of m_inf -- limit-order trap")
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
def m_of(bs,bt):
    n,N,Sig,cfgs=setup(2,2)
    K=np.exp(bt*(cfgs@cfgs.T)); Mf=np.exp(bs*Sig)
    T=Mf[:,None]*K*Mf[None,:]; T=(T+T.T)/2
    w=np.linalg.eigvalsh(T); w=np.sort(w)[::-1]
    if w[0]<=0: return np.nan
    return -np.log(w[1]/w[0])
print("  === how m behaves in the two limits ===")
print("  %-12s %-30s"%("bt","m(bs, bt) for bs = 1, 2, 4, 8, 16"))
for bt in (0.5,1.0,1.5,2.0,3.0):
    row=[m_of(bs,bt) for bs in (1.0,2.0,4.0,8.0,16.0)]
    print("  %-12.1f %s"%(bt," ".join("%12.6e"%x for x in row)))
print()
print("  reading: fix bt, increase bs.  if m decreases and stabilises, m_inf(bt) is")
print("  the saturation value.  then ask how that saturation value depends on bt.")
print()
print("  === the OTHER order: fix bs, increase bt ===")
print("  %-12s %-30s"%("bs","m(bs, bt) for bt = 0.5, 1, 1.5, 2, 3"))
for bs in (1.0,2.0,4.0,8.0):
    row=[m_of(bs,bt) for bt in (0.5,1.0,1.5,2.0,3.0)]
    print("  %-12.1f %s"%(bs," ".join("%12.6e"%x for x in row)))
print()
print("  => if the two orders give different answers, m_inf(bt) is NOT the physical gap")
print("     and the lower bound m>=m_inf must be interpreted with the right order.")
