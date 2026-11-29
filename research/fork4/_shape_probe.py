import numpy as np
from scipy.sparse.linalg import LinearOperator, eigsh
print("EST PEAK: 0.3 GB")
print("="*78)
print("R141 (round 35): the shape probe -- is it degenerate on a torus ?")
print("="*78)
print()
print("  for Z_2 gauge theory on a torus of size Lx x Ly:")
print("     links = 2*Lx*Ly ,  plaquettes = Lx*Ly ,  configs = 2^(2 Lx Ly)")
print("  => fixing the LINK COUNT fixes V = Lx*Ly, hence the PLAQUETTE COUNT.")
print("  => and a torus has NO boundary, so there is no perimeter.")
print("  => shapes with the same V are related by relabelling links.")
print()
print("  test: (2,3) vs (1,6)   -- both V=6, 12 links, 6 plaquettes")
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
    M=np.array([[np.exp(bt),np.exp(-bt)],[np.exp(-bt),np.exp(bt)]])
    Mf=np.exp(bs*Sig)
    op=LinearOperator((N,N),matvec=lambda v: Mf*Kapply(Mf*v,n,M),dtype=float)
    w=eigsh(op,k=2,which='LA',return_eigenvectors=False,tol=1e-10); w=np.sort(w)[::-1]
    return -np.log(w[1]/w[0])
print("  %-8s %-8s %-14s %-14s %-14s"%("shape","links","Sigma spectrum","m_inf(bt=0.5)","m_inf(bt=1.0)"))
for (Lx,Ly) in [(2,3),(1,6),(3,2),(6,1)]:
    n,N,Sig=setup(Lx,Ly)
    print("  %-8s %-8d %-14s %-14.8f %-14.8f"%("%dx%d"%(Lx,Ly),n,str(sorted(set(Sig.tolist()))),m_inf(Lx,Ly,8.0,0.5),m_inf(Lx,Ly,8.0,1.0)))
print()
print("  => if all four shapes agree, the torus shape is irrelevant and the")
print("     shape probe CANNOT distinguish area from perimeter.")
print()
print("  === what a genuine discriminator would need ===")
print("  (a) a BOUNDARY (open boundary conditions) so that a perimeter exists;")
print("  (b) or a non-translation-invariant coupling;")
print("  (c) or a different gauge group where links != 2V is not forced.")
print("  => all three change the model, not just the measurement.")
