import numpy as np
print("EST PEAK: 0.05 GB")
print("="*78)
print("R153b (round 49): the second representation, with C as an OPERATOR")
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
def analyse(Lx,Ly,bs,bt):
    n,N,Sig,cfgs=setup(Lx,Ly)
    K=np.exp(bt*(cfgs@cfgs.T)); Mf=np.exp(bs*Sig)
    T=Mf[:,None]*K*Mf[None,:]; T=(T+T.T)/2
    w,V=np.linalg.eigh(T); o=np.argsort(w)[::-1]; w=w[o]; V=V[:,o]
    m=-np.log(w[1]/w[0])
    # C^{op} kernel = sum_l l_l l'_l = cfgs @ cfgs^T
    Cop=cfgs@cfgs.T
    # expectation in the T-inner-product: <f|C^op|g> ; eigenvectors normalised in R^N
    def expC(k):
        v=V[:,k]; return float(v@(Cop@v))/(v@v)
    return m,expC(0),expC(1),N
print("  %-6s %-14s %-16s %-16s %-14s"%("bt","m","<C>_1","<C>_2","<C>_2-<C>_1"))
bts=[0.2,0.5,1.0,1.5,2.0,3.0]
ms=[]; ds=[]
for bt in bts:
    m,c1,c2,N=analyse(2,2,1.0,bt)
    ms.append(m); ds.append(c2-c1)
    print("  %-6.1f %-14.6f %-16.6f %-16.6f %-14.6f"%(bt,m,c1,c2,c2-c1))
ms=np.array(ms); ds=np.array(ds); bts=np.array(bts)
print()
print("  integral of 2(<C>_2-<C>_1):")
if hasattr(np,'trapezoid'):
    integ=np.trapezoid(2*ds,bts)
else:
    integ=np.sum((2*ds)[1:]+(2*ds)[:-1])/2*np.diff(bts)
print("    trapz over [0.2,3.0] = %.6f"%integ)
print("    m(0.2)-m(3.0)        = %.6f"%(ms[0]-ms[-1]))
print()
print("  NOTE the operator C^op has kernel sum_l l_l l'_l ; its diagonal is n (constant),")
print("  so the MULTIPLICATION operator C = n would give <C>_1 = <C>_2 identically --")
print("  hence the gradient identity MUST use C^op, not the multiplication operator.")
