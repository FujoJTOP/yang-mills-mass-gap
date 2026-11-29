import numpy as np
print("EST PEAK: 0.3 GB")
print("="*78)
print("R208: m as a function of beta_t at fixed beta_s -- is there a minimum ?")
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
n,N,Sig,cfgs=setup(2,2); C=cfgs@cfgs.T
print("  (2,2): N=8, N_p=4 ; Sigma in %s"%sorted(set(np.round(Sig,6).tolist())))
print()
print("  [T] beta_t -> inf : K -> e^{beta_t N} I  =>  T -> e^{beta_t N} M_f^2 (diagonal)")
print("      => m -> 2 beta_s * (gap in Sigma) = 2 beta_s * 2 = 4 beta_s   (for Z2 2D)")
print()
for bs in (0.5,1.0):
    print("  === beta_s = %.1f : m vs beta_t ==="%bs)
    print("  %-10s %-18s %-18s %-10s"%("beta_t","m","4*beta_s (predicted limit)","note"))
    prev=None
    for bt in (0.2,0.5,1.0,1.5,2.0,3.0,4.0,6.0,8.0):
        K=np.exp(bt*C); Mf=np.exp(bs*Sig)
        T_=Mf[:,None]*K*Mf[None,:]; T_=(T_+T_.T)/2
        w=np.linalg.eigvalsh(T_); w=np.sort(w)[::-1]
        m=-np.log(w[1]/w[0])
        note=""
        if prev is not None:
            note="up" if m>prev else "DOWN"
        print("  %-10.1f %-18.6e %-18.2f %-10s"%(bt,m,4*bs,note))
        prev=m
    print()
