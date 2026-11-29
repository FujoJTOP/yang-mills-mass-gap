import numpy as np
print("EST PEAK: 0.3 GB")
print("="*78)
print("R206: the diagonal + off-diagonal splitting of T -- and why it is vacuous")
print("="*78)
print()
print("  [T] T = M_f K M_f is similar to M_f^2 K (via M_f).  so lam(T) = lam(M_f^2 K).")
print("      write M_f^2 K = D + R with D diagonal:")
print("        D_l = exp(2 beta_s Sigma_l + beta_t N)")
print("        R_lm = exp(2 beta_s Sigma_l) exp(beta_t C(l,m))   (m != l)")
print("  [T] row sum of K is l-independent:  sum_m exp(beta_t C(l,m)) = (2 cosh beta_t)^N.")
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
Np=float(Sig.max())
C=cfgs@cfgs.T
print("  (2,2): N=%d, N_p=%.0f"%(n,Np))
print()
print("  [T] D_max = exp(2 beta_s N_p + beta_t N);  ||R||_inf = exp(2 beta_s N_p)((2cosh beta_t)^N - e^{beta_t N})")
print("  [T] so ||R||/D_max = (1 + e^{-2 beta_t})^N - 1   (independent of beta_s!)")
print()
print("  %-8s %-16s %-16s %-16s %-14s"%("beta","||R||/D_max","crude lower bd","exact m","useful?"))
for b in (0.5,1.0,1.2,1.5,2.0):
    x=(1+np.exp(-2*b))**n - 1
    bd=-np.log((1+x)/(1-x)) if x<1 else -np.inf
    K=np.exp(b*C); Mf=np.exp(b*Sig)
    T_=Mf[:,None]*K*Mf[None,:]; T_=(T_+T_.T)/2
    w=np.linalg.eigvalsh(T_); w=np.sort(w)[::-1]
    m=-np.log(w[1]/w[0])
    print("  %-8.2f %-16.6f %-16s %-16.6e %-14s"%(b,x,("%.4f"%bd) if np.isfinite(bd) else "-inf",m,"NO"))
print()
print("  [T] the crude bound is -ln((1+x)/(1-x)); with x>0 this is ALWAYS negative.")
print("      so it can never certify m>0.  (This is the same 'compact then empty' phenomenon.)")
