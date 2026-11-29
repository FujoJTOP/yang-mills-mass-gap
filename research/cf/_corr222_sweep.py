import numpy as np, io, sys, time, json
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
t0=time.time()
OUT=open("research/cf/_corr222_stable.out","w",encoding="utf-8")
def P(s):
    OUT.write(s+"\n"); OUT.flush(); print(s)
P("EST PEAK: 1.9 GB")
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
L=(2,2,2); NL,plaq,tp,n2=build(L); N=2**NL
for beta in (0.3,0.5,0.7,1.0,1.5):
    ts=time.time()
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
    idx=np.arange(N,dtype=np.int64)
    Sig=np.zeros(N)
    for pl in plaq:
        tot=np.zeros(N,dtype=np.int64)
        for l in pl: tot^=((idx>>l)&1)
        Sig+=1.0-2.0*tot
    Mf=np.exp(-beta/2*(len(plaq)-Sig)); del Sig
    Fh=wht(F); del F
    def mv(v):
        z=wht((Mf*v).copy()); z*=Fh; z=wht(z); z/=N
        return Mf*z
    from scipy.sparse.linalg import LinearOperator, eigsh
    A=LinearOperator((N,N),matvec=lambda v: mv(v.astype(np.float64)).astype(np.float32),dtype=np.float32)
    vals,vecs=eigsh(A,k=1,which='LA',tol=1e-7,maxiter=120)
    lam0=float(vals[0])
    phi=vecs[:,0].astype(np.float64); phi/=np.linalg.norm(phi)
    tot=np.zeros(N,dtype=np.int64)
    for l in plaq[0]: tot^=((idx>>l)&1)
    qv=(1.0-2.0*tot).astype(np.float64); del tot, idx
    qbar=float(qv@(phi*phi))
    v=qv*phi-qbar*phi; nv=np.linalg.norm(v); v/=nv
    P(" ")
    P("=== beta=%.2f === lam0=%.8e  <q>=%.10f  ||v||=%.6e  [%.0fs]"%(beta,lam0,qbar,nv,time.time()-ts))
    w=v.copy(); lognorm=0.0; prev=None
    for n in range(1,25):
        z=mv(w)/lam0
        nz=np.linalg.norm(z)
        if nz<1e-280 or nz>1e280: P("  norm out of range at n=%d"%n); break
        w=z/nz; lognorm+=np.log(nz)
        ov=float(v@w)
        a=(lognorm-np.log(max(abs(ov),1e-300)))/n
        s="%.6f"%(a-prev) if prev is not None else ""
        P("  n=%-3d  -ln|C|/n=%-14.8f  localslope=%s"%(n,a,s))
        prev=a
    del Fh, Mf, phi, v, w, z
P(" ")
P("total elapsed %.0fs"%(time.time()-t0))
OUT.close()
