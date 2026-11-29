import numpy as np
print("EST PEAK: 0.6 GB")
print("="*78)
print("R207: the EXACT gap at beta_s=0, and the path-dependence of the exponent")
print("="*78)
print()
print("  [T] at beta_s=0, T = K, and K(l,m) = prod_l exp(beta l_l m_l).")
print("      per link the 2x2 block [[e^b, e^-b],[e^-b, e^b]] has eigenvalues 2cosh b, 2sinh b.")
print("      => K's eigenvalues are (2cosh b)^{N-k} (2sinh b)^k , k=0..N")
print("      => lam1 = (2cosh b)^N ,  lam2 = (2cosh b)^{N-1}(2sinh b)")
print("      => m(0,beta) = -ln( tanh beta )   EXACT")
print()
print("  [T] and R199: sigma(beta) = -ln tanh(beta) in the thermodynamic limit.")
print("      => at beta_s = 0:  m = sigma  EXACTLY  =>  m/sqrt(sigma) = sqrt(sigma) -> 0.")
print()
print("  === verify m(0,beta) = -ln tanh(beta) numerically ===")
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
print("  %-8s %-18s %-18s %-14s"%("beta","m(0,beta) exact","-ln tanh(beta)","diff"))
for b in (0.3,0.6,1.0,1.5,2.0):
    K=np.exp(b*C)
    w=np.linalg.eigvalsh((K+K.T)/2); w=np.sort(w)[::-1]
    m=-np.log(w[1]/w[0])
    print("  %-8.2f %-18.10f %-18.10f %-14.2e"%(b,m,-np.log(np.tanh(b)),abs(m+np.log(np.tanh(b)))))
print()
print("  === path dependence of the exponent ===")
def m2(bs,bt):
    K=np.exp(bt*C); Mf=np.exp(bs*Sig)
    T_=Mf[:,None]*K*Mf[None,:]; T_=(T_+T_.T)/2
    w=np.linalg.eigvalsh(T_); w=np.sort(w)[::-1]
    return -np.log(w[1]/w[0])
print("  %-8s %-16s %-16s"%("beta","m(beta,0)","m(beta,beta)"))
for b in (0.5,1.0,1.5,2.0):
    print("  %-8.2f %-16.6e %-16.6e"%(b,m2(b,0.0),m2(b,b)))
print()
print("  [T] beta_s=0 path: m ~ 2 exp(-2 beta)   (from -ln tanh)")
print("  [T] beta_s=beta_t path: m ~ exp(-8 beta) (R196)")
print("  => the EXPONENT depends on the direction in coupling space.")
print("  => but along BOTH paths m/sqrt(sigma) -> 0, so R199's verdict is robust.")
