import numpy as np
from scipy.sparse.linalg import LinearOperator, eigsh
print("EST PEAK: 2.0 GB")
print("="*78)
print("R142 (round 36): the (3,4) torus -- aspect 0.75, between (3,3) and (2,4)")
print("="*78)
print()
def setup(Lx,Ly):
    links=[(x,y,mu) for x in range(Lx) for y in range(Ly) for mu in (0,1)]
    idx={l:i for i,l in enumerate(links)}; n=len(links); N=2**n
    Sig=np.zeros(N)
    # build Sigma without materialising a huge bit matrix: use strides
    for x in range(Lx):
        for y in range(Ly):
            a=idx[(x,y,0)]; b=idx[((x+1)%Lx,y,1)]; c=idx[(x,(y+1)%Ly,0)]; d=idx[(x,y,1)]
            s=np.ones(N)
            for i in (a,b,c,d):
                # sign of bit i: +1 if bit=1 else -1 ; via reshaping
                v=np.ones(N)
                step=1<<i
                block=np.ones(2*step); block[:step]=-1.0; block[step:]=1.0
                v=block[np.arange(N)%(2*step)]
                s*=v
            Sig+=s
    return n,N,Sig
def Kapply(v,n,M):
    w=v.reshape([2]*n)
    for ax in range(n):
        w=np.tensordot(M,w,axes=([1],[ax])); w=np.moveaxis(w,0,ax)
    return w.reshape(-1)
def m_inf(Lx,Ly,bs,bt):
    n,N,Sig=setup(Lx,Ly)
    print("    (shape %dx%d: n=%d, N=%d, Sigma values %s)"%(Lx,Ly,n,N,sorted(set(Sig.tolist()))))
    M=np.array([[np.exp(bt),np.exp(-bt)],[np.exp(-bt),np.exp(bt)]])
    Mf=np.exp(bs*Sig)
    op=LinearOperator((N,N),matvec=lambda v: Mf*Kapply(Mf*v,n,M),dtype=float)
    w=eigsh(op,k=2,which='LA',return_eigenvectors=False,tol=1e-8,maxiter=400)
    w=np.sort(w)[::-1]
    return -np.log(w[1]/w[0])
print("  === aspect series at bt=0.5 ===")
print("  %-8s %-8s %-6s %-16s"%("shape","aspect","V","m_inf(bt=0.5)"))
for (Lx,Ly) in [(3,3),(3,4),(2,4)]:
    val=m_inf(Lx,Ly,8.0,0.5)
    print("  %-8s %-8.3f %-6d %-16.8f"%("%dx%d"%(Lx,Ly),Lx/Ly,Lx*Ly,val))
print()
print("  => (3,4) sits between (3,3) [aspect 1.0] and (2,4) [aspect 0.5].")
print("     if it is much closer to (3,3), the shape dependence is weak near square.")
