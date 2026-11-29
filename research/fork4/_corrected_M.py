import numpy as np
print("EST PEAK: 0.1 GB")
print("="*78)
print("R191 (round 4): CORRECTED M -- the diagonal must be INCLUDED")
print("="*78)
print()
print("  R190 set M's diagonal to -inf.  But K(l,l) = prod_l exp(beta*l_l*l_l) = exp(beta*N)")
print("  is physically present in T = M_f K M_f.  So the diagonal is NOT zero.")
print("  [T] M_ll = 2 Sigma_l + N ; max at flat configs: 2*4 + 8 = 16.")
print("  => the correct lambda_1^trop is 16, not 12.")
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
C=cfgs@cfgs.T
M=Sig[:,None]+Sig[None,:]+C          # <-- diagonal INCLUDED
print("  M diagonal values: %s"%sorted(set(np.round(np.diag(M),6).tolist())))
print("  M max (tropical lambda_1) = %.4f"%M.max())
print("  attained at diagonal? %s"%bool(np.isclose(np.diag(M).max(),M.max())))
print("  number of entries attaining the max: %d"%int(np.sum(np.isclose(M,M.max()))))
print()
print("  === eigenvalues of the TRUE T(beta) = exp(beta M) (entrywise) ===")
print("  %-6s %-14s %-14s %-14s %-14s"%("beta","(1/b)ln l1","(1/b)ln l2","(1/b)ln l3","-ln(l2/l1)"))
for b in (1.0,1.5,2.0,2.5,3.0):
    T_=np.exp(b*M)
    w=np.linalg.eigvalsh(T_); w=np.sort(w)[::-1]
    print("  %-6.1f %-14.6f %-14.6f %-14.6f %-14.6e"%(b,np.log(w[0])/b,np.log(w[1])/b,np.log(w[2])/b,-np.log(w[1]/w[0])))
print()
print("  === cross-check against the ORIGINAL construction T = M_f K M_f ===")
print("  (must agree exactly)")
for b in (1.0,2.0):
    K=np.exp(b*C); Mf=np.exp(b*Sig)
    T2=Mf[:,None]*K*Mf[None,:]
    T1=np.exp(b*M)
    print("  beta=%.1f : ||T_true - exp(b M)|| / ||T_true|| = %.3e"%(b,np.linalg.norm(T2-T1)/np.linalg.norm(T2)))
