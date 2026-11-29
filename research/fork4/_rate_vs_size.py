import numpy as np
print("EST PEAK: 0.6 GB")
print("="*78)
print("R137 (round 31): does the rate of m_inf depend on the lattice SIZE ?")
print("="*78)
print()
def make(Lx,Ly):
    links=[(x,y,mu) for x in range(Lx) for y in range(Ly) for mu in (0,1)]
    idx={l:i for i,l in enumerate(links)}
    n=len(links)
    cfgs=np.array([[1 if (m>>i)&1 else -1 for i in range(n)] for m in range(2**n)],dtype=float)
    plaq=[]
    for x in range(Lx):
        for y in range(Ly):
            a=idx[(x,y,0)]; b=idx[((x+1)%Lx,y,1)]
            c=idx[(x,(y+1)%Ly,0)]; d=idx[(x,y,1)]
            plaq.append((a,b,c,d))
    Sig=np.array([sum(c[0]*c[1]*c[2]*c[3] for (a,b,cc,d) in plaq) for c in cfgs])
    return cfgs,Sig
def m_of(bs,K,Sig):
    Mf=np.exp(bs*Sig)
    T=Mf[:,None]*K*Mf[None,:]; T=(T+T.T)/2
    w=np.linalg.eigvalsh(T); w=np.sort(w)[::-1]
    return -np.log(w[1]/w[0])
for (Lx,Ly) in [(2,2),(2,3),(3,3)]:
    n=2*Lx*Ly
    if 2**n>300000:
        print("  (%dx%d): %d configs -- SKIPPED (too big)"%(Lx,Ly,2**n)); continue
    cfgs,Sig=make(Lx,Ly)
    N=len(cfgs)
    print("  %dx%d torus : %d links, %d configs, Sigma values %s"%(Lx,Ly,n,N,sorted(set(Sig.tolist()))))
    for bt in (0.5,1.0,1.5,2.0):
        S=cfgs@cfgs.T; K=np.exp(bt*S)
        vals=[m_of(bs,K,Sig) for bs in (2.0,4.0,8.0)]
        mm=vals[-1]
        print("     bt=%-5.1f : m_inf = %.8f   (bs=2:%0.6f, 4:%0.6f, 8:%0.6f)"%(bt,mm,*vals))
    print()
print("  === rate extraction: fit ln m_inf vs beta_t ===")
for (Lx,Ly) in [(2,2),(2,3)]:
    cfgs,Sig=make(Lx,Ly); S=cfgs@cfgs.T
    bts=np.array([0.4,0.6,0.8,1.0,1.2,1.6]); ms=[]
    for bt in bts:
        K=np.exp(bt*S); ms.append(m_of(8.0,K,Sig))
    ms=np.array(ms); ok=ms>1e-14
    if ok.sum()>=2:
        c=np.polyfit(bts[ok],np.log(ms[ok]),1)
        print("  %dx%d : slope = %.4f  (rate) ; intercept %.4f"%(Lx,Ly,-c[0],c[1]))
print()
print("  => if the slope is size-independent, the rate is a bulk quantity and the")
print("     lower bound m >= e^{-rate*beta} is intrinsically weaker than e^{-2.69 beta}.")
