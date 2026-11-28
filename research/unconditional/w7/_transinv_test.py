import numpy as np, itertools
print("EST PEAK: 0.1 GB")
def ising1d_transfer(L,beta,h=0.0):
    n=1<<L
    S=np.array([[ (s>>i)&1 for i in range(L)] for s in range(n)],dtype=np.int8)
    sig=1-2*S.astype(float)
    T=np.zeros((n,n))
    for a in range(n):
        T[a]=np.exp(beta*(sig[a]@sig.T)+h*(sig.sum(axis=1)+sig[a].sum())/2)
    return T
print("=== 1D Ising chain, translation-invariant transfer matrix ===")
print("   (a) is Perron vector uniform (=> translation invariant)?")
print("   (b) tau(P) vs (1/(2lam1)) max_{i,k} sum_j |T_ij - T_kj|")
print("   (c) does a FAR-SHIFTED pair (i vs translation(i)) reach TV ~ 2*lam1 ?")
print()
for L in (3,4,5):
    for beta in (0.3,1.0,2.0):
        T=ising1d_transfer(L,beta)
        w,V=np.linalg.eigh(T); o=np.argsort(w)[::-1]; w=w[o]; V=V[:,o]
        v=np.abs(V[:,0]); 
        unif = np.allclose(v/np.linalg.norm(v), np.ones(len(v))/np.sqrt(len(v)), atol=1e-9)
        lam1=w[0]
        # tau with uniform v
        n=T.shape[0]
        pairs_diff = np.abs(T[:,None,:]-T[None,:,:]).sum(axis=2)   # (i,k)
        tau = 0.5*pairs_diff.max()/lam1
        # far-shifted pair: translate spin config by L//2
        nshift=L//2
        shifts=[]
        for i in range(n):
            bits=[(i>>b)&1 for b in range(L)]
            j=sum(bits[(b+nshift)%L]<<b for b in range(L))
            shifts.append(j)
        far = 0.5*pairs_diff[np.arange(n),np.array(shifts)].max()/lam1
        r=w[1]/w[0]
        print("  L=%d beta=%.1f : Perron-uniform=%-5s tau=%.10f  far-shift-tau=%.10f  lam2/lam1=%.10f"%(L,beta,unif,tau,far,r))
    print()
