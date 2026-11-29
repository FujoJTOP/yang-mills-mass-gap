import numpy as np
from scipy.sparse.linalg import LinearOperator, eigsh
print("EST PEAK: 1.1 GB")
print("="*78)
print("R142 (round 36, v4): (3,4) torus -- ncv=6 to cap ARPACK workspace")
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
            par=(np.bitwise_count(base & mask) & 1)
            Sig += (1.0-2.0*par); del par
    del base
    return n,N,Sig
def Kapply(v,n,M):
    w=v.reshape([2]*n)
    for ax in range(n):
        w=np.tensordot(M,w,axes=([1],[ax])); w=np.moveaxis(w,0,ax)
    return w.reshape(-1)
def m_inf(Lx,Ly,bs,bt,ncv=6,maxiter=200):
    n,N,Sig=setup(Lx,Ly)
    M=np.array([[np.exp(bt),np.exp(-bt)],[np.exp(-bt),np.exp(bt)]])
    Mf=np.exp(bs*Sig); del Sig
    op=LinearOperator((N,N),matvec=lambda v: Mf*Kapply(Mf*v,n,M),dtype=float)
    w=eigsh(op,k=2,which='LA',return_eigenvectors=False,tol=1e-6,maxiter=maxiter,ncv=ncv)
    w=np.sort(w)[::-1]
    return -np.log(w[1]/w[0])
print("  N=2^24=16777216 ; one float64 vector = 134 MB ; ncv=6 -> ARPACK ~0.8 GB")
print()
print("  %-8s %-8s %-6s %-16s"%("shape","aspect","V","m_inf(bt=0.5)"))
try:
    val=m_inf(3,4,8.0,0.5)
    print("  %-8s %-8.3f %-6d %-16.8f"%("3x4",3/4,12,val))
except Exception as e:
    print("  FAILED:",type(e).__name__,str(e)[:200])
print()
print("  reference (R141): (3,3) aspect 1.00 -> 0.33391 ; (2,4) aspect 0.50 -> 0.21419")
print("                    (2,3) aspect 0.67 -> 0.30582")
print()
print("  => if (3,4) is close to (3,3), the shape dependence is weak near square.")
print("     linear interpolation in aspect between (3,3) and (2,4) would give")
print("     ~0.5*(0.33391+0.21419) = 0.27405 ; a value ABOVE that means near-square wins.")
