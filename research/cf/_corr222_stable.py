import numpy as np, io, sys, time
from scipy.sparse.linalg import LinearOperator, eigsh
t0=time.time(); sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
print("EST PEAK: 1.9 GB")
def build(L):
    Lx,Ly,Lz=L; n2=Lx*Ly*Lz
    def sid(x,y,z): return (x*Ly+y)*Lz+z
    def lid(x,y,z,d): return d*n2+sid(x%Lx,y%Ly,z%Lz)
    NL=3*n2; plaq=[]
    for x in range(Lx):
        for y in range(Ly):
            for z in range(Lz):
                for (a,b) in ((0,1),(0,2),(1,2)):
                    e1=[0,0,0]; e2=[0,0,0]; e1[a]=1; e2[b]=1
                    plaq.append([lid(x,y,z,a),lid(x+e1[0],y+e1[1],z+e1[2],b),
                                 lid(x,y,z,b),lid(x+e2[0],y+e2[1],z+e2[2],a)])
    tp=[]
    for x in range(Lx):
        for y in range(Ly):
            for z in range(Lz):
                for d,dd in enumerate(((1,0,0),(0,1,0),(0,0,1))):
                    tp.append((sid(x,y,z),sid((x+dd[0])%Lx,(y+dd[1])%Ly,(z+dd[2])%Lz),lid(x,y,z,d)))
    return NL,plaq,tp,n2
def wht(a):
    n=a.size; h=1
    while h<n:
        v=a.reshape(-1,2,h); x=v[:,0,:].copy(); y=v[:,1,:].copy()
        v[:,0,:]=x+y; v[:,1,:]=x-y; h*=2
    return a
def buildF(L,beta):
    NL,plaq,tp,n2=build(L); N=2**NL
    F=np.zeros(N)
    for u0 in range(2**n2):
        u0d=[(u0//(2**s))%2 for s in range(n2)]
        d=np.zeros(NL)
        for (s1,s2,ll) in tp: d[ll]+= 1.0 if u0d[s1]==u0d[s2] else -1.0
        arr=np.ones(1)
        for ll in range(NL):
            n=arr.size; a=np.exp(beta*d[ll]); b=np.exp(-beta*d[ll])
            new=np.empty(2*n); new[:n]=arr*a; new[n:]=arr*b; arr=new
        F+=arr
        if time.time()-t0>150: print("  TIME GUARD buildF"); raise SystemExit(3)
    return F,NL,plaq,tp,n2
def analyse(L,beta,beta_label):
    F,NL,plaq,tp,n2=buildF(L,beta); N=2**NL
    idx=np.arange(N,dtype=np.int64)
    Sig=np.zeros(N)
    for pl in plaq:
        tot=np.zeros(N,dtype=np.int64)
        for l in pl: tot^=((idx>>l)&1)
        Sig+=1.0-2.0*tot
    Mf=np.exp(-beta/2*(len(plaq)-Sig)); del Sig
    Fh=wht(F); del F
    print("  F done %.0fs"%(time.time()-t0))
    def mv(v):
        z=wht((Mf*v).copy()); z*=Fh; z=wht(z); z/=N
        return Mf*z
    # float64 operator for iteration; float32 for eigsh (speed)
    A32=LinearOperator((N,N),matvec=lambda v: mv(v.astype(np.float64)).astype(np.float32),dtype=np.float32)
    vals,_=eigsh(A32,k=1,which='LA',tol=1e-7,maxiter=120)
    lam0=float(vals[0])
    print("  lam0=%.8e  (%.0fs)"%(lam0,time.time()-t0))
    _,vecs=eigsh(A32,k=1,which='LA',tol=1e-7,maxiter=120)
    phi=vecs[:,0].astype(np.float64); phi/=np.linalg.norm(phi)
    tot=np.zeros(N,dtype=np.int64)
    for l in plaq[0]: tot^=((idx>>l)&1)
    qv=(1.0-2.0*tot).astype(np.float64); del tot
    qbar=float(qv@(phi*phi))
    v=qv*phi-qbar*phi; nv=np.linalg.norm(v); v/=nv
    print("  <q>=%.10f  ||(q-<q>)phi_0||=%.6e"%(qbar,nv))
    # w_n = (T/lam0)^n v, renormalised each step; track log norm
    w=v.copy(); lognorm=0.0; ratios=[]
    for n in range(1,41):
        z=mv(w)/lam0
        nz=np.linalg.norm(z)
        if nz<1e-280 or nz>1e280:
            print("  step %d: norm out of range (%.3e)"%(n,nz)); break
        w=z/nz; lognorm+=np.log(nz)
        ratios.append((n,lognorm,float(v@w)))
    print("  n   -ln|C(n)|/n       local slope")
    prev=None
    for (n,ln,ov) in ratios:
        a=ln-np.log(max(abs(ov),1e-300))
        s=""
        if prev is not None: s="%.6f"%(a-prev)
        prev=a
        print("  %-3d %-17.8f %s"%(n,a/n,s))
    print("  elapsed %.0fs"%(time.time()-t0))
for beta in (0.5,1.0):
    print("=== beta=%.2f  L=(2,2,2) ==="%beta)
    analyse((2,2,2),beta,"b%.1f"%beta)
