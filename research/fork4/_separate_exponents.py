import numpy as np
from scipy.sparse.linalg import LinearOperator, eigsh
print("EST PEAK: 0.6 GB")
print("="*78)
print("R143 (round 38): separate the beta_t exponent from the volume effect")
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
def m_inf(Lx,Ly,bs,bt,ncv=8):
    n,N,Sig=setup(Lx,Ly)
    M=np.array([[np.exp(bt),np.exp(-bt)],[np.exp(-bt),np.exp(bt)]])
    Mf=np.exp(bs*Sig); del Sig
    op=LinearOperator((N,N),matvec=lambda v: Mf*Kapply(Mf*v,n,M),dtype=float)
    w=eigsh(op,k=2,which='LA',return_eigenvectors=False,tol=1e-9,maxiter=400,ncv=ncv)
    w=np.sort(w)[::-1]
    return -np.log(w[1]/w[0])
bts=np.array([0.3,0.5,0.7,1.0,1.3,1.6,2.0])
print("  %-8s %-16s %-16s %-14s"%("bt","m_inf(2x2)","m_inf(3x3)","ratio 3x3/2x2"))
data=[]
for bt in bts:
    a=m_inf(2,2,8.0,bt); b=m_inf(3,3,8.0,bt)
    data.append((bt,a,b,a/b))
    print("  %-8.1f %-16.8e %-16.8e %-14.4f"%(bt,a,b,a/b))
data=np.array(data)
print()
print("  === exponent extraction (least squares on usable range) ===")
for name,col,lo in [("2x2",1,1e-13),("3x3",2,1e-13)]:
    y=data[:,col]; ok=y>lo
    if ok.sum()>=3:
        c=np.polyfit(data[ok,0],np.log(y[ok]),1)
        print("  %-6s : slope = %+.4f  (rate %.4f) ; usable points %d"%(name,c[0],-c[0],ok.sum()))
print()
print("  => if the two rates agree, the beta_t exponent is volume-independent")
print("     (the volume effect is a prefactor, not a rate).")
print("  => if they differ, the exponent itself is volume-dependent.")
print()
print("  === ratio trend (data-driven) ===")
r=data[:,3]
print("     ratio at bt=0.3,0.5,0.7,1.0,1.3,1.6,2.0 :",np.round(r,4).tolist())
print("     monotone decreasing in bt? ",bool(np.all(np.diff(r)<1e-9)))
