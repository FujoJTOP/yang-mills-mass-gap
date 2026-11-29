import numpy as np
from scipy.sparse.linalg import LinearOperator, eigsh
print("EST PEAK: 0.35 GB")
print("="*78)
print("R139 (round 33): power law check on 2x4 via matrix-free Lanczos")
print("="*78)
print()
def setup(Lx,Ly):
    links=[(x,y,mu) for x in range(Lx) for y in range(Ly) for mu in (0,1)]
    idx={l:i for i,l in enumerate(links)}
    n=len(links); N=2**n
    # Sigma for all configs (bit i <-> sign -1 if bit=0? use sign = +1 if bit=1)
    m=np.arange(N)
    bits=((m[:,None]>>np.arange(n)[None,:])&1).astype(np.int8)
    sign=2*bits-1                      # +1 / -1
    Sig=np.zeros(N)
    for x in range(Lx):
        for y in range(Ly):
            a=idx[(x,y,0)]; b=idx[((x+1)%Lx,y,1)]
            c=idx[(x,(y+1)%Ly,0)]; d=idx[(x,y,1)]
            Sig+=sign[:,a]*sign[:,b]*sign[:,c]*sign[:,d]
    return n,N,sign,Sig
def Kapply(v,n,M):
    # K = M^{tensor n} ; apply by contracting each axis
    w=v.reshape([2]*n)
    for ax in range(n):
        w=np.tensordot(M,w,axes=([1],[ax]))
        w=np.moveaxis(w,0,ax)
    return w.reshape(-1)
def m_inf(Lx,Ly,bs,bt,k=2):
    n,N,sign,Sig=setup(Lx,Ly)
    M=np.array([[np.exp(bt),np.exp(-bt)],[np.exp(-bt),np.exp(bt)]])
    Mf=np.exp(bs*Sig)
    def mv(v):
        return Mf*Kapply(Mf*v,n,M)
    op=LinearOperator((N,N),matvec=mv,dtype=float)
    w=eigsh(op,k=k,which='LA',return_eigenvectors=False,tol=1e-10)
    w=np.sort(w)[::-1]
    return -np.log(w[1]/w[0])
print("  torus   links  configs   Sigma spectrum")
info={}
for (Lx,Ly) in [(2,2),(2,3),(2,4)]:
    n,N,sign,Sig=setup(Lx,Ly)
    info[(Lx,Ly)]=(n,N)
    print("  %-7s %-6d %-9d %s"%("%dx%d"%(Lx,Ly),n,N,sorted(set(Sig.tolist()))))
print()
print("  === m_inf on 2x2, 2x3, 2x4 ===")
print("  %-8s %-16s %-16s %-16s"%("bt","2x2","2x3","2x4"))
vals={}
for bt in (0.3,0.5,1.0,1.5):
    row=[]
    for (Lx,Ly) in [(2,2),(2,3),(2,4)]:
        row.append(m_inf(Lx,Ly,8.0,bt))
    vals[bt]=row
    print("  %-8.1f %-16.8f %-16.8f %-16.8f"%(bt,*row))
print()
print("  === power-law fit: m_inf ~ A * V^{-alpha} , V = Lx*Ly ===")
print("  %-8s %-12s %-12s"%("bt","alpha(2x2->2x3)","alpha(2x3->2x4)"))
for bt in (0.3,0.5,1.0,1.5):
    a,b,c=vals[bt]
    V1,V2,V3=4.0,6.0,8.0
    al1=-np.log(a/b)/np.log(V2/V1)
    al2=-np.log(b/c)/np.log(V3/V2)
    print("  %-8.1f %-12.4f %-12.4f"%(bt,al1,al2))
print()
print("  => if alpha is CONSTANT (same for both intervals), the decay is a clean power law.")
print("  => if alpha grows, the decay is faster than any fixed power (-> exponential in L).")
