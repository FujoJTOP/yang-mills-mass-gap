import numpy as np
print("EST PEAK: 0.1 GB")
print("="*78)
print("R190 (round 3): why is the gap 8 and not 2 ?  (top eigenvalues vs tropical levels)")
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
n,N,Sig,cfgs=setup(2,2)
C=cfgs@cfgs.T; M=Sig[:,None]+Sig[None,:]+C
np.fill_diagonal(M,-np.inf)
print("  === top eigenvalues of T(beta) and their (1/beta) ln scaling ===")
print("  %-6s %-14s %-14s %-14s %-14s"%("beta","lam1","lam2","lam3","(1/b)ln(lam2/lam1)"))
rows=[]
for b in (2.0,3.0,4.0,5.0):
    T_=np.exp(b*M)
    w=np.linalg.eigvalsh(T_); w=np.sort(w)[::-1]
    rows.append((b,w))
    print("  %-6.1f %-14.4e %-14.4e %-14.4e %-14.6f"%(b,w[0],w[1],w[2],np.log(w[1]/w[0])/b))
print()
print("  === the scaling of each eigenvalue: (1/b) ln lam_k ===")
print("  %-6s %-12s %-12s %-12s"%("beta","(1/b)ln l1","(1/b)ln l2","(1/b)ln l3"))
for b,w in rows:
    print("  %-6.1f %-12.6f %-12.6f %-12.6f"%(b,np.log(w[0])/b,np.log(w[1])/b,np.log(w[2])/b))
print()
print("  tropical levels were 12, 10, 8, 6, 4, ...")
print()
print("  === check: is (1/b)ln lam1 -> 12 ? ===")
for b,w in rows:
    print("    beta=%.1f : (1/b)ln lam1 = %.4f"%(b,np.log(w[0])/b))
print()
print("  === and the SECOND level: which M-value does lam2 saturate to ? ===")
for b,w in rows:
    print("    beta=%.1f : (1/b)ln lam2 = %.4f"%(b,np.log(w[1])/b))
