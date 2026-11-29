import numpy as np
print("EST PEAK: 0.05 GB")
print("="*78)
print("R154 (round 50): settle the beta_t gradient identity numerically")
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
def m_of(bs,bt):
    n,N,Sig,cfgs=setup(2,2)
    K=np.exp(bt*(cfgs@cfgs.T)); Mf=np.exp(bs*Sig)
    T=Mf[:,None]*K*Mf[None,:]; T=(T+T.T)/2
    w=np.linalg.eigvalsh(T); w=np.sort(w)[::-1]
    return -np.log(w[1]/w[0])
bs=1.0
print("  %-6s %-14s %-16s"%("bt","m","dm/dbt (numeric)"))
print("  %-6s %-14s %-16s"%("", "", "(central difference)"))
for bt in (0.3,0.5,0.7,1.0,1.3,1.6,2.0):
    h=1e-4
    d=(m_of(bs,bt+h)-m_of(bs,bt-h))/(2*h)
    print("  %-6.1f %-14.6f %-16.6f"%(bt,m_of(bs,bt),d))
print()
print("  === candidate formulas ===")
n,N,Sig,cfgs=setup(2,2)
Cop=cfgs@cfgs.T
print("  %-6s %-14s %-14s %-14s %-14s"%("bt","<C>_1","<C>_2","<C>_1-<C>_2","2*(...)") )
for bt in (0.3,0.5,0.7,1.0,1.3,1.6,2.0):
    K=np.exp(bt*(cfgs@cfgs.T)); Mf=np.exp(bs*Sig)
    T=Mf[:,None]*K*Mf[None,:]; T=(T+T.T)/2
    w,V=np.linalg.eigh(T); o=np.argsort(w)[::-1]; w=w[o]; V=V[:,o]
    # canonical expectation of C^op in the T-eigenbasis (plain inner product)
    e1=V[:,0]@(Cop@V[:,0])/(V[:,0]@V[:,0])
    e2=V[:,1]@(Cop@V[:,1])/(V[:,1]@V[:,1])
    # M_f-weighted version: phi = M_f psi ; <phi|C^op M_f^{-2}|phi> ... test simpler variants
    phi0=Mf*V[:,0]; phi1=Mf*V[:,1]
    w1=phi0@(Cop@(V[:,0]))/(phi0@phi0)   # = <M_f psi|C^op|psi>/<M_f psi|M_f psi>
    w2=phi1@(Cop@(V[:,1]))/(phi1@phi1)
    print("  %-6.1f %-14.6f %-14.6f %-14.6f %-14.6f"%(bt,e1,e2,e1-e2,2*(e1-e2)))
print()
print("  compare the numeric dm/dbt column above with the <C>_1-<C>_2 and 2(<C>_1-<C>_2) columns.")
