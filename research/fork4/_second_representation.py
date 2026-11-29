import numpy as np
print("EST PEAK: 0.05 GB")
print("="*78)
print("R153 (round 49): the SECOND exact integral representation (positive integrand)")
print("="*78)
print()
print("  from R117:  dm/dbeta_t = 2(<C>_1 - <C>_2) ,  C = sum_l c_l")
print("  and      :  m(beta_s, beta_t) -> 0 as beta_t -> infinity   (K -> delta)")
print("  =>       :  m(beta_s,beta_t) = 2 int_{beta_t}^{inf} (<C>_2 - <C>_1) dbeta_t'")
print("  the integrand is POSITIVE iff m decreases in beta_t.")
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
def Cdiag(n,N,cfgs):
    # C(l,l') = sum_l l_l l'_l ; the DIAGONAL element C(l,l) = number of links = n
    return np.full(N,float(n))
def m_and_C(Lx,Ly,bs,bt):
    n,N,Sig,cfgs=setup(Lx,Ly)
    K=np.exp(bt*(cfgs@cfgs.T)); Mf=np.exp(bs*Sig)
    T=Mf[:,None]*K*Mf[None,:]; T=(T+T.T)/2
    w,V=np.linalg.eigh(T); o=np.argsort(w)[::-1]; w=w[o]; V=V[:,o]
    m=-np.log(w[1]/w[0])
    # <C>_k = sum_l |V[l,k]|^2 C(l,l) / <V_k|V_k>  ; but C is the KERNEL, not diagonal.
    # the correct object is the expectation of the operator K^{-1} dK/dbt, i.e. log-derivative.
    # instead compute directly: <C>_k := sum_{l,l'} V[l,k] c_l(l,l') V[l',k] / (V_k.V_k)
    Cl=np.zeros((N,N))
    # c_l(l,l') = l_l l'_l  -> the operator whose diagonal is n
    Cl=cfgs@cfgs.T
    norm=np.sum(V*V,axis=0)
    CE=np.array([ (V[:,k]@Cl@V[:,k])/norm[k] for k in range(2)])
    return m,CE
print("  %-6s %-6s %-14s %-16s %-16s %-14s"%("bs","bt","m","<C>_1","<C>_2","<C>_2-<C>_1"))
prev=None
for bt in (0.2,0.5,1.0,1.5,2.0,3.0):
    m,CE=m_and_C(2,2,1.0,bt)
    print("  %-6.1f %-6.1f %-14.6f %-16.6f %-16.6f %-14.6f"%(1.0,bt,m,CE[0],CE[1],CE[1]-CE[0]))
print()
print("  consistency check: integrate 2*(<C>_2-<C>_1) over bt by trapezoid,")
print("  compare with m(bt=0.2) - m(bt=3.0) (the exact difference).")
bts=np.array([0.2,0.5,1.0,1.5,2.0,3.0,5.0,8.0])
ms=[];ds=[]
for bt in bts:
    m,CE=m_and_C(2,2,1.0,bt); ms.append(m); ds.append(CE[1]-CE[0])
ms=np.array(ms); ds=np.array(ds)
integ=np.trapz(2*ds,bts)
print("    trapz of 2(<C>_2-<C>_1) over [0.2,8] = %.6f"%integ)
print("    m(0.2)-m(8)                        = %.6f"%(ms[0]-ms[-1]))
print("    (the integrand must be truncated at bt=8; m(8) is already tiny)")
