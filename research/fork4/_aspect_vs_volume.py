import numpy as np
from scipy.sparse.linalg import LinearOperator, eigsh
print("EST PEAK: 0.9 GB")
print("="*78)
print("R142 (round 35b): is the 'volume dependence' actually an ASPECT-RATIO effect ?")
print("="*78)
print()
def setup(Lx,Ly):
    links=[(x,y,mu) for x in range(Lx) for y in range(Ly) for mu in (0,1)]
    idx={l:i for i,l in enumerate(links)}; n=len(links); N=2**n
    m=np.arange(N); bits=((m[:,None]>>np.arange(n)[None,:])&1).astype(np.int8); sign=2*bits-1
    Sig=np.zeros(N)
    for x in range(Lx):
        for y in range(Ly):
            a=idx[(x,y,0)]; b=idx[((x+1)%Lx,y,1)]; c=idx[(x,(y+1)%Ly,0)]; d=idx[(x,y,1)]
            Sig+=sign[:,a]*sign[:,b]*sign[:,c]*sign[:,d]
    return n,N,Sig
def Kapply(v,n,M):
    w=v.reshape([2]*n)
    for ax in range(n):
        w=np.tensordot(M,w,axes=([1],[ax])); w=np.moveaxis(w,0,ax)
    return w.reshape(-1)
def m_inf(Lx,Ly,bs,bt):
    n,N,Sig=setup(Lx,Ly)
    if N>3_000_000: return np.nan
    M=np.array([[np.exp(bt),np.exp(-bt)],[np.exp(-bt),np.exp(bt)]])
    Mf=np.exp(bs*Sig)
    op=LinearOperator((N,N),matvec=lambda v: Mf*Kapply(Mf*v,n,M),dtype=float)
    w=eigsh(op,k=2,which='LA',return_eigenvectors=False,tol=1e-9); w=np.sort(w)[::-1]
    return -np.log(w[1]/w[0])
print("  === FIXED V, varying aspect ===")
print("  %-8s %-6s %-8s %-14s %-14s"%("shape","V","links","m_inf(bt=0.5)","m_inf(bt=1.0)"))
groups={6:[(1,6),(2,3),(3,2)],8:[(1,8),(2,4),(4,2)],9:[(1,9),(3,3)]}
for V,shapes in groups.items():
    for (Lx,Ly) in shapes:
        if 2*(Lx*Ly)>22: continue
        print("  %-8s %-6d %-8d %-14.8f %-14.8f"%("%dx%d"%(Lx,Ly),V,2*V,m_inf(Lx,Ly,8.0,0.5),m_inf(Lx,Ly,8.0,1.0)))
    print()
print("  === the ORIGINAL series (Lx=2 fixed, Ly growing) ===")
print("  %-8s %-8s %-14s %-14s"%("shape","aspect","m_inf(bt=0.5)","m_inf(bt=1.0)"))
for Ly in (2,3,4,5):
    print("  %-8s %-8.2f %-14.8f %-14.8f"%("%dx%d"%(2,Ly),2.0/Ly,m_inf(2,Ly,8.0,0.5),m_inf(2,Ly,8.0,1.0)))
print()
print("  === interpretation ===")
print("  if (3,3) >> (2,4) at comparable V, the drop along Lx=2 is an ASPECT effect,")
print("  not a volume effect.  the (1,N) tori are the extreme thin case.")
