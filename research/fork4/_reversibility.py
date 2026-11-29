import numpy as np
print("EST PEAK: 0.05 GB")
print("="*78)
print("R170 (round 68): is w = exp(2 bs Sigma) a REVERSIBLE measure for T ?")
print("="*78)
print()
print("  detailed balance needs  T(l,m) w(m) = T(m,l) w(l).")
print("  T(l,m) = exp(bs Sigma(l)) K(l,m) exp(bs Sigma(m)) ,  K symmetric.")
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
bs=1.0; bt=1.0
K=np.exp(bt*(cfgs@cfgs.T)); Mf=np.exp(bs*Sig)
T_=Mf[:,None]*K*Mf[None,:]; T_=(T_+T_.T)/2
w=np.exp(2*bs*Sig)
# check detailed balance:  T(l,m) w(m) vs T(m,l) w(l)
lhs=T_*w[None,:]
rhs=(T_*w[:,None])
print("  ||T(l,m)w(m) - T(m,l)w(l)|| / ||...|| = %.6e"%(np.linalg.norm(lhs-rhs)/np.linalg.norm(lhs)))
print()
# ratio
mask=(T_>1e-12)
ratio=lhs[mask]/rhs[mask]
print("  distribution of the ratio T(l,m)w(m)/(T(m,l)w(l)):")
print("    min %.6e  max %.6e  median %.6e"%(ratio.min(),ratio.max(),np.median(ratio)))
print()
print("  the ratio should be 1 everywhere for detailed balance.  instead it spans")
print("  e^{2 bs (Sigma(m)-Sigma(l))}, i.e. it is NOT 1.  so w is not reversible.")
print()
# and what IS the reversible measure?  pi = V1^2
wv,V=np.linalg.eigh(T_); o=np.argsort(wv)[::-1]; V=V[:,o]
pi=V[:,0]**2
lhs2=T_*pi[None,:]; rhs2=T_*pi[:,None]
print("  check with pi = V1^2 :")
print("    ||T(l,m)pi(m) - T(m,l)pi(l)|| / ||...|| = %.6e"%(np.linalg.norm(lhs2-rhs2)/np.linalg.norm(lhs2)))
