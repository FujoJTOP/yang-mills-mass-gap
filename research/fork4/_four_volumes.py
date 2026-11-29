import numpy as np
from scipy.sparse.linalg import LinearOperator, eigsh
print("EST PEAK: 0.9 GB")
print("="*78)
print("R140 (round 34): four volumes -- is ln m_inf linear in L, L^2, or V ?")
print("="*78)
print()
def setup(Lx,Ly):
    links=[(x,y,mu) for x in range(Lx) for y in range(Ly) for mu in (0,1)]
    idx={l:i for i,l in enumerate(links)}
    n=len(links); N=2**n
    m=np.arange(N); bits=((m[:,None]>>np.arange(n)[None,:])&1).astype(np.int8); sign=2*bits-1
    Sig=np.zeros(N)
    for x in range(Lx):
        for y in range(Ly):
            a=idx[(x,y,0)]; b=idx[((x+1)%Lx,y,1)]
            c=idx[(x,(y+1)%Ly,0)]; d=idx[(x,y,1)]
            Sig+=sign[:,a]*sign[:,b]*sign[:,c]*sign[:,d]
    return n,N,sign,Sig
def Kapply(v,n,M):
    w=v.reshape([2]*n)
    for ax in range(n):
        w=np.tensordot(M,w,axes=([1],[ax])); w=np.moveaxis(w,0,ax)
    return w.reshape(-1)
def m_inf(Lx,Ly,bs,bt):
    n,N,sign,Sig=setup(Lx,Ly)
    M=np.array([[np.exp(bt),np.exp(-bt)],[-0+np.exp(-bt),np.exp(bt)]])
    Mf=np.exp(bs*Sig)
    mv=lambda v: Mf*Kapply(Mf*v,n,M)
    op=LinearOperator((N,N),matvec=mv,dtype=float)
    w=eigsh(op,k=2,which='LA',return_eigenvectors=False,tol=1e-10)
    w=np.sort(w)[::-1]
    return -np.log(w[1]/w[0])
tori=[(2,2),(2,3),(2,4),(2,5)]
print("  torus   links  configs")
for (Lx,Ly) in tori:
    n,N,_,_=setup(Lx,Ly)
    print("  %-7s %-6d %-9d"%("%dx%d"%(Lx,Ly),n,N))
print()
print("  === ln m_inf vs L_y (Lx=2 fixed) ===")
print("  %-8s %-12s %-12s %-12s %-12s"%("bt","Ly=2","3","4","5"))
res={}
for bt in (0.3,0.5,1.0,1.5):
    row=[]
    for (Lx,Ly) in tori:
        row.append(m_inf(Lx,Ly,8.0,bt))
    res[bt]=row
    print("  %-8.1f %-12.6e %-12.6e %-12.6e %-12.6e"%(bt,*row))
print()
print("  === model comparison: R^2 of ln m_inf against L, L^2, V=2Ly ===")
L=np.array([2.,3.,4.,5.]); L2=L**2; V=2*L
print("  %-8s %-10s %-10s %-10s %-14s"%("bt","R2(L)","R2(L^2)","R2(V)","best"))
for bt in (0.3,0.5,1.0,1.5):
    y=np.log(np.array(res[bt]))
    def r2(x):
        A=np.vstack([x,np.ones_like(x)]).T
        c,_,_,_=np.linalg.lstsq(A,y,rcond=None)
        pred=A@c; ss=1-np.sum((y-pred)**2)/np.sum((y-y.mean())**2)
        return ss,c
    r_L,cL=r2(L); r_L2,cL2=r2(L2); r_V,cV=r2(V)
    best=max([(r_L,"L"),(r_L2,"L^2"),(r_V,"V")])
    print("  %-8.1f %-10.5f %-10.5f %-10.5f %-14s"%(bt,r_L,r_L2,r_V,best[1]+" (%.5f)"%best[0]))
    print("           slopes: L:%.4f  L^2:%.4f  V:%.4f"%(cL[0],cL2[0],cV[0]))
print()
print("  => the model with R^2 closest to 1 decides the functional form.")
