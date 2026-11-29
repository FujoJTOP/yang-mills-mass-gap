import numpy as np
print("EST PEAK: 0.6 GB")
print("="*78)
print("R138 (round 32): size dependence of m_inf, CORRECT Sigma, double implementation")
print("="*78)
print()
def build(Lx,Ly):
    links=[(x,y,mu) for x in range(Lx) for y in range(Ly) for mu in (0,1)]
    idx={l:i for i,l in enumerate(links)}
    n=len(links)
    cfgs=np.array([[1 if (m>>i)&1 else -1 for i in range(n)] for m in range(2**n)],dtype=float)
    # implementation A: explicit loop with the CORRECT link indices
    SigA=np.zeros(len(cfgs))
    for x in range(Lx):
        for y in range(Ly):
            a=idx[(x,y,0)]; b=idx[((x+1)%Lx,y,1)]
            c=idx[(x,(y+1)%Ly,0)]; d=idx[(x,y,1)]
            SigA += cfgs[:,a]*cfgs[:,b]*cfgs[:,c]*cfgs[:,d]
    # implementation B: vectorised via a different route (matrix of plaquette supports)
    P=np.zeros((Lx*Ly,n))
    k=0
    for x in range(Lx):
        for y in range(Ly):
            a=idx[(x,y,0)]; b=idx[((x+1)%Lx,y,1)]
            c=idx[(x,(y+1)%Ly,0)]; d=idx[(x,y,1)]
            P[k,[a,b,c,d]]=1.0; k+=1
    # product over the support = exp(i pi * sum over support of (1-cfg)/2) for Z2 -> just multiply
    SigB=np.zeros(len(cfgs))
    for k2 in range(Lx*Ly):
        supp=np.where(P[k2]>0)[0]
        prod=np.ones(len(cfgs))
        for i in supp: prod*=cfgs[:,i]
        SigB+=prod
    return cfgs,SigA,SigB
def m_inf(bs,K,Sig):
    Mf=np.exp(bs*Sig)
    T=Mf[:,None]*K*Mf[None,:]; T=(T+T.T)/2
    w=np.linalg.eigvalsh(T); w=np.sort(w)[::-1]
    if w[0]<=0: return np.nan
    return -np.log(w[1]/w[0])
print("  %-8s %-10s %-26s %-26s"%("torus","configs","Sigma spectrum (impl A)","match impl B?"))
data={}
for (Lx,Ly) in [(2,2),(2,3)]:
    cfgs,SigA,SigB=build(Lx,Ly)
    ok=np.allclose(SigA,SigB)
    print("  %-8s %-10d %-26s %-26s"%("%dx%d"%(Lx,Ly),len(cfgs),str(sorted(set(SigA.tolist()))),"YES" if ok else "NO"))
    data[(Lx,Ly)]=(cfgs,SigA)
print()
print("  === m_inf vs beta_t, both tori ===")
print("  %-8s %-16s %-16s %-12s"%("bt","m_inf (2x2)","m_inf (2x3)","rel.diff"))
for bt in (0.3,0.5,0.8,1.0,1.5,2.0,2.5):
    out=[]
    for key in [(2,2),(2,3)]:
        cfgs,Sig=data[key]; K=np.exp(bt*(cfgs@cfgs.T))
        out.append(m_inf(8.0,K,Sig))
    rel=abs(out[0]-out[1])/max(abs(out[1]),1e-30)
    print("  %-8.1f %-16.8f %-16.8f %-12.3e"%(bt,out[0],out[1],rel))
print()
print("  => if the two columns agree, m_inf is size-independent on these two tori.")
print("  => if they differ, the lower bound is finite-size and does NOT immediately")
print("     give an infinite-volume statement.")
