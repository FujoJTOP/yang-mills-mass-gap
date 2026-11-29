import numpy as np, io, sys, time
from scipy.sparse.linalg import eigsh, LinearOperator
t0=time.time()
print("EST PEAK: 3.0 GB")
def build(L):
    Lx,Ly,Lz=L; n2=Lx*Ly*Lz
    def sid(x,y,z): return (x*Ly+y)*Lz+z
    def lid(x,y,z,d): return d*n2 + sid(x,y,z)
    NL=3*n2
    plaq=[]
    for x in range(Lx):
        for y in range(Ly):
            for z in range(Lz):
                for (a,b) in ((0,1),(0,2),(1,2)):
                    e1=[0,0,0]; e2=[0,0,0]; e1[a]=1; e2[b]=1
                    plaq.append([lid(x,y,z,a), lid(x+e1[0],y+e1[1],z+e1[2],b),
                                 lid(x,y,z,b), lid(x+e2[0],y+e2[1],z+e2[2],a)])
    tp=[]
    for x in range(Lx):
        for y in range(Ly):
            for z in range(Lz):
                for d,dd in enumerate(((1,0,0),(0,1,0),(0,0,1))):
                    tp.append((( sid(x,y,z),
                                sid((x+dd[0])%Lx,(y+dd[1])%Ly,(z+dd[2])%Lz),
                                lid(x,y,z,d) )))
    return NL,plaq,tp,n2
def wht(x):
    y=x.copy(); N=y.size; m=1
    while m<N:
        y=y.reshape(-1,2,m)
        a=y[:,0,:].copy(); b=y[:,1,:].copy()
        y[:,0,:]=a+b; y[:,1,:]=a-b
        y=y.reshape(-1)
        m*=2
    return y
def run(L,beta):
    NL,plaq,tp,n2=build(L); N=1<<NL
    idx=np.arange(N,dtype=np.int64)
    Sig=np.zeros(N)
    for pl in plaq:
        p=((idx>>pl[0])&1)^((idx>>pl[1])&1)^((idx>>pl[2])&1)^((idx>>pl[3])&1)
        Sig+=(1-2*p)
    Mf=np.exp(-beta/2*(len(plaq)-Sig)); del Sig
    # K_hat(S) via subset products over u0 ; t_l = tanh(beta*d_l)
    board=[[] for _ in range(NL)]
    for k,(s1,s2,l) in enumerate(tp): board[l].append(k)
    Khat=np.zeros(N)
    const=2.0**NL
    for u0 in range(1<<n2):
        c=np.array([ 1.0 if (((u0>>s1)&1)==((u0>>s2)&1)) else -1.0 for (s1,s2,l) in tp])
        d=np.zeros(NL)
        for l in range(NL): d[l]=c[board[l]].sum() if board[l] else 0.0
        t=np.tanh(beta*d)
        C=np.prod(np.cosh(beta*d)) if np.all(np.abs(beta*d)<700) else 0.0
        act=np.nonzero(np.abs(t)>1e-13)[0]
        if act.size==0:
            Khat[0]+=const*C; continue
        # enumerate subsets of act only
        nz=act.size
        sub=np.zeros(1<<nz,dtype=np.int64)
        for i in range(nz): sub |= (np.arange(1<<nz)>>i & 1).astype(np.int64) << act[i]
        vals=np.zeros(1<<nz)
        vals[0]=1.0
        for i in range(nz):
            m=np.arange(1<<nz)
            has=(m>>i)&1
            vals[has==1]=vals[has==0]*t[act[i]]
        np.add.at(Khat, sub, const*C*vals)
    print("  beta=%.2f  nnz(Khat)=%d / %d  (%.3f%%)"%(beta,np.count_nonzero(Khat),N,100.0*np.count_nonzero(Khat)/N))
    def mv(f):
        g=Mf*f
        h=wht(g); h=h*Khat; h=wht(h)/N
        return Mf*h
    A=LinearOperator((N,N),matvec=mv,dtype=float)
    ev=eigsh(A,k=3,which='LA',tol=1e-11,maxiter=800,ncv=12,return_eigenvectors=False)
    ev=np.sort(ev)
    return ev, -np.log(ev[1]/ev[2])
if __name__=="__main__":
    L=(2,2,2)
    print("="*78); print("Z2 4D (2,2,2) exact transfer matrix, matrix-free"); print("="*78)
    for beta in (0.2,0.3,0.4):
        ev,m=run(L,beta)
        print("  beta=%.2f  top3=%s  m=%.10e"%(beta,["%.6e"%x for x in ev],m))
    print("  elapsed %.1fs"%(time.time()-t0))
