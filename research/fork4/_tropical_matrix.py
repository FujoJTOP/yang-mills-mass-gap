import numpy as np
print("EST PEAK: 0.1 GB")
print("="*78)
print("R188 (new goal T, round 1): the tropical matrix M and its spectrum")
print("="*78)
print()
print("  T(beta)_{lm} = exp(beta * M_{lm})  entrywise,   M_{lm} = Sigma_l + Sigma_m + C(l,m)")
print("  [T] for a SYMMETRIC real matrix:  max cycle mean = max_{l != m} M_{lm}")
print("      (proof: any cycle mean is an average of edge weights, each <= max edge;")
print("       and the 2-cycle on the max edge attains it.)")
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
M=Sig[:,None]+Sig[None,:]+C
np.fill_diagonal(M,-np.inf)   # no self-loops
print("  Z2 (2,2): N=%d configs, Sigma in %s"%(N,sorted(set(Sig.tolist()))))
print()
lt1=M.max()
idx=np.unravel_index(np.argmax(M),M.shape)
print("  [T] lambda_1^trop = max_{l!=m} M_lm = %.6f"%lt1)
print("      attained at l=%d (Sigma=%.1f), m=%d (Sigma=%.1f), C=%d"%(idx[0],Sig[idx[0]],idx[1],Sig[idx[1]],C[idx]))
print()
# how many pairs attain the max?  (degeneracy of the tropical eigenvalue)
cnt=int(np.sum(M>=lt1-1e-12))
print("  number of ordered pairs attaining lambda_1^trop: %d  (out of %d)"%(cnt,N*(N-1)))
print()
print("  === the ACTUAL tropical asymptotic: m(beta)/beta ===")
def m_of(bs,bt):
    K=np.exp(bt*C); Mf=np.exp(bs*Sig)
    T_=Mf[:,None]*K*Mf[None,:]; T_=(T_+T_.T)/2
    w=np.linalg.eigvalsh(T_); w=np.sort(w)[::-1]
    return -np.log(w[1]/w[0])
print("  %-8s %-16s %-16s"%("beta","m(beta,beta)","m/beta"))
for b in (1.0,1.5,2.0,2.5,3.0,3.5,4.0):
    m=m_of(b,b)
    print("  %-8.1f %-16.6e %-16.6e"%(b,m,m/b))
print()
print("  => if m/beta -> 0, then Delta_trop := lambda_1^trop - lambda_2^trop = 0")
print("     i.e. (T2) HOLDS and the gap comes from the DEGENERACY LIFTING.")
