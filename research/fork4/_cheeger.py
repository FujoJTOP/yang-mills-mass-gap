import numpy as np
print("EST PEAK: 0.05 GB")
print("="*78)
print("R158 (round 54): the 7th species -- Cheeger conductance")
print("="*78)
print()
print("  Cheeger:  Phi^2/2 <= 1 - lambda_2/lambda_1 <= 2 Phi")
print("  so (I3f) [1-lambda2/lambda1 >= c a] is equivalent (up to squares) to Phi >= c a.")
print("  Phi = min_S  sum_{l in S, m not in S} T(l,m) pi(l) / (pi(S)(1-pi(S)))")
print("  with pi the stationary measure of the normalised kernel.")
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
bt=1.0
K=np.exp(bt*(cfgs@cfgs.T))
print("  %-6s %-14s %-16s %-16s %-14s"%("bs","m","1-lam2/lam1","Phi (subset scan)","m vs -ln(1-Phi)"))
for bs in (0.5,1.0,2.0,4.0):
    Mf=np.exp(bs*Sig)
    T=Mf[:,None]*K*Mf[None,:]; T=(T+T.T)/2
    w,V=np.linalg.eigh(T); w=np.sort(w)[::-1]
    m=-np.log(w[1]/w[0])
    gap=1-w[1]/w[0]
    # approximate Phi by scanning cuts defined by a threshold on Sigma (and on a random
    # coordinate), which is the physically relevant bottleneck.
    pi=V[:,0]**2; pi=pi/pi.sum()
    best=1e9
    # cuts: by Sigma value
    for thr in sorted(set(Sig.tolist())):
        S=np.where(Sig<=thr)[0]
        if len(S)==0 or len(S)==N: continue
        massS=pi[S].sum()
        flow=0.0
        mask=np.zeros(N,bool); mask[S]=True
        F=T[:,:][mask][:,~mask]
        # symmetric normalised flow: sum_{l in S,m notin S} T(l,m)
        flow=T[np.ix_(S,~mask)].sum()
        if massS>0 and massS<1:
            val=flow/(massS*(1-massS))
            best=min(best,val)
    print("  %-6.1f %-14.6f %-16.6e %-16.6e %-14s"%(bs,m,gap,best,"-"))
print()
print("  NOTE: the cut scan above uses raw T (unnormalised).  the Cheeger constant needs")
print("  the kernel normalised to have pi as stationary measure; the values above are a")
print("  crude proxy.  the POINT is whether Phi is exponentially small or ~1/L.")
print()
print("  === scaling check: is Phi ~ 1/L or ~ exp(-c*beta) ? ===")
for bs in (0.5,2.0):
    vals=[]
    for (Lx,Ly) in [(2,2),(2,3)]:
        n2,N2,Sig2,cfgs2=setup(Lx,Ly)
        K2=np.exp(bt*(cfgs2@cfgs2.T)); Mf2=np.exp(bs*Sig2)
        T2=Mf2[:,None]*K2*Mf2[None,:]; T2=(T2+T2.T)/2
        w2,V2=np.linalg.eigh(T2); w2=np.sort(w2)[::-1]
        vals.append((Lx*Ly,-np.log(w2[1]/w2[0]),w2[1]/w2[0]))
    print("  bs=%.1f : (V, m, lam2/lam1) = %s"%(" ".join("")+"%.1f"%bs,str([(a,round(b,6),round(c,6)) for a,b,c in vals])))
