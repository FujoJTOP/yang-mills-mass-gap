import numpy as np
print("EST PEAK: 0.05 GB")
print("="*78)
print("R144 (round 39): is m_inf the gap of K restricted to the FLAT sector ?")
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
            par=(np.bitwise_count(base & mask) & 1)
            Sig += (1.0-2.0*par); del par
    return n,N,Sig
def full_m_inf(Lx,Ly,bs,bt):
    n,N,Sig=setup(Lx,Ly)
    cfgs=((np.arange(N)[:,None]>>np.arange(n)[None,:])&1).astype(float)*2-1
    K=np.exp(bt*(cfgs@cfgs.T))
    Mf=np.exp(bs*Sig)
    T=Mf[:,None]*K*Mf[None,:]; T=(T+T.T)/2
    w=np.linalg.eigvalsh(T); w=np.sort(w)[::-1]
    return -np.log(w[1]/w[0])
def flat_gap(Lx,Ly,bt):
    n,N,Sig=setup(Lx,Ly)
    flat=np.where(Sig>=Sig.max()-1e-9)[0]
    cfgs=((np.arange(N)[:,None]>>np.arange(n)[None,:])&1).astype(float)*2-1
    Kf=np.exp(bt*(cfgs[flat]@cfgs[flat].T))
    w=np.linalg.eigvalsh(Kf); w=np.sort(w)[::-1]
    return -np.log(w[1]/w[0]), len(flat), N
print("  %-8s %-6s %-6s %-16s %-16s %-12s"%("shape","flat","N","m_inf (bs=8)","gap(K|flat)","agree?"))
for (Lx,Ly) in [(2,2),(2,3),(3,3)]:
    for bt in (0.5,1.0,1.5):
        mi=full_m_inf(Lx,Ly,8.0,bt)
        gf,nf,N=flat_gap(Lx,Ly,bt)
        print("  %-8s %-6d %-6d %-16.8f %-16.8f %-12s"%("%dx%d"%(Lx,Ly),nf,N,mi,gf,"YES" if abs(mi-gf)<1e-6 else "NO"))
    print()
print("  === interpretation ===")
print("  at bs=inf, M_f projects onto {Sigma = max} = the FLAT configurations.")
print("  so T -> P_flat K P_flat and m_inf should equal the gap of K|flat.")
print("  the comparison above decides whether that identification is correct.")
