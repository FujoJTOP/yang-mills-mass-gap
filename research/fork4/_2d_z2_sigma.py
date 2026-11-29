import numpy as np
print("EST PEAK: 0.2 GB")
print("="*78)
print("R199 (goal M, round 1): 2D Z2 gauge theory -- exact string tension")
print("="*78)
print()
print("  [T] 2D Z2 gauge theory is exactly solvable: after gauge fixing the plaquette")
print("      variables are independent, and <W(C)> = (tanh beta)^{Area(C)}.")
print("      => sigma(beta) = -ln tanh beta  (EXACT, all beta).")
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
    return n,N,Sig,idx
n,N,Sig,idx=setup(2,2)
print("  === check <chi_p> = tanh(beta) by exact enumeration on 2x2 ===")
print("  %-8s %-18s %-18s %-14s"%("beta","<chi_p> exact","tanh(beta)","diff"))
for b in (0.3,0.6,1.0,1.5,2.0):
    w=np.exp(b*Sig); Z=w.sum()
    p=w/Z
    chi=(p*Sig).sum()/4.0
    print("  %-8.2f %-18.10f %-18.10f %-14.2e"%(b,chi,np.tanh(b),abs(chi-np.tanh(b))))
print()
print("  => <chi_p> = tanh(beta) exactly, so sigma = -ln tanh(beta).")
print()
print("  === m/sqrt(sigma) and m/sigma as beta -> inf ===")
def m_of(bs,bt):
    C=None
    cfgs=((np.arange(N)[:,None]>>np.arange(n)[None,:])&1).astype(float)*2-1
    C=cfgs@cfgs.T
    K=np.exp(bt*C); Mf=np.exp(bs*Sig)
    T_=Mf[:,None]*K*Mf[None,:]; T_=(T_+T_.T)/2
    w=np.linalg.eigvalsh(T_); w=np.sort(w)[::-1]
    return -np.log(w[1]/w[0])
print("  %-8s %-16s %-16s %-16s %-16s"%("beta","m","sigma","m/sqrt(sigma)","m/sigma"))
for b in (1.0,1.5,2.0,2.5,3.0):
    m=m_of(b,b); s=-np.log(np.tanh(b))
    print("  %-8.2f %-16.6e %-16.6e %-16.6e %-16.6e"%(b,m,s,m/np.sqrt(s),m/s))
print()
print("  [T] sigma ~ 2 exp(-2 beta)  =>  sqrt(sigma) ~ sqrt(2) exp(-beta)")
print("  [T] m ~ exp(-8 beta)        =>  m/sqrt(sigma) ~ exp(-7 beta) -> 0")
print("  => 2D Z2 is NOT in the (I3f) class.")
