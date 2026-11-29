import numpy as np
from scipy.sparse.linalg import LinearOperator, eigsh
print("EST PEAK: 1.2 GB")
print("="*78)
print("R142 (round 36, v2): (3,4) torus -- memory-efficient Sigma via popcount")
print("="*78)
print()
assert hasattr(np,'bitwise_count'), "numpy>=2.0 required"
def setup(Lx,Ly):
    links=[(x,y,mu) for x in range(Lx) for y in range(Ly) for mu in (0,1)]
    idx={l:i for i,l in enumerate(links)}; n=len(links); N=2**n
    Sig=np.zeros(N)
    base=np.arange(N,dtype=np.int64)
    for x in range(Lx):
        for y in range(Ly):
            a=idx[(x,y,0)]; b=idx[((x+1)%Lx,y,1)]; c=idx[(x,(y+1)%Ly,0)]; d=idx[(x,y,1)]
            mask=(1<<a)|(1<<b)|(1<<c)|(1<<d)
            # chi_p = (-1)^(4 - sum bits) = (-1)^(sum bits) since 4 is even
            par=(np.bitwise_count(base & np.int64(mask)) & 1)
            Sig += (1.0-2.0*par)
            del par
    return n,N,Sig
def Kapply(v,n,M):
    w=v.reshape([2]*n)
    for ax in range(n):
        w=np.tensordot(M,w,axes=([1],[ax])); w=np.moveaxis(w,0,ax)
    return w.reshape(-1)
def m_inf(Lx,Ly,bs,bt):
    n,N,Sig=setup(Lx,Ly)
    sv=sorted(set(Sig.tolist()))
    print("    %dx%d : n=%d N=%d Sigma=%s"%(Lx,Ly,n,N,sv)); del Sig
    Sig=setup(Lx,Ly)[2]
    M=np.array([[np.exp(bt),np.exp(-bt)],[np.exp(-bt),np.exp(bt)]])
    Mf=np.exp(bs*Sig)
    op=LinearOperator((N,N),matvec=lambda v: Mf*Kapply(Mf*v,n,M),dtype=float)
    w=eigsh(op,k=2,which='LA',return_eigenvectors=False,tol=1e-7,maxiter=300)
    w=np.sort(w)[::-1]
    return -np.log(w[1]/w[0])
print("  %-8s %-8s %-6s %-16s"%("shape","aspect","V","m_inf(bt=0.5)"))
for (Lx,Ly) in [(3,4)]:
    val=m_inf(Lx,Ly,8.0,0.5)
    print("  %-8s %-8.3f %-6d %-16.8f"%("%dx%d"%(Lx,Ly),Lx/Ly,Lx*Ly,val))
print()
print("  reference (from R141):")
print("    (3,3) aspect 1.00 V=9  m_inf = 0.33391")
print("    (2,4) aspect 0.50 V=8  m_inf = 0.21419")
print("    (2,3) aspect 0.67 V=6  m_inf = 0.30582")
