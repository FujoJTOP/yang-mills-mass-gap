import numpy as np, io, sys, time
from scipy.sparse.linalg import LinearOperator, eigsh
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_corr222_beta3.out","w",encoding="utf-8")
def P(s):
    OUT.write(s+"\n"); OUT.flush(); print(s)
P("EST PEAK: 1.7 GB   [DEFLATION: remove phi_0 each step]")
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
idx=np.arange(N,dtype=np.int64)
def sig_of(pl):
    t=np.zeros(N,dtype=np.int64)
    for l in pl: t^=((idx>>l)&1)
    return 1.0-2.0*t.astype(np.float64)
Sig=np.zeros(N,dtype=np.float64)
for pl in plaq: Sig+=sig_of(pl)
qv0=sig_of(plaq[0])
P("N=%d n_tp=%d n_plaq=%d"%(N,len(tp),len(plaq)))
for beta in (0.3,0.5,0.7,1.0,1.5,2.0):
    ts=time.time()
    F=np.zeros(N,dtype=np.float32)
    for u0 in range(2**n2):
        u0d=[(u0//(2**s))%2 for s in range(n2)]
        d=np.zeros(NL)
        for (s1,s2,ll) in tp: d[ll]+= 1.0 if u0d[s1]==u0d[s2] else -1.0
        arr=np.ones(1,dtype=np.float32)
        for ll in range(NL):
            n=arr.size; a=np.float32(np.exp(beta*d[ll])); b=np.float32(np.exp(-beta*d[ll]))
            new=np.empty(2*n,dtype=np.float32); new[:n]=arr*a; new[n:]=arr*b; arr=new
        F+=arr
    Mf64=np.exp(-beta/2*(len(plaq)-Sig))
    Fh=wht(F.copy()).astype(np.float64).astype(np.float32); del F
    Mf32=Mf64.astype(np.float32)
    def mv32(v):
        z=wht((Mf32*v).copy()); z*=Fh; z=wht(z); z*=np.float32(1.0/N)
        return Mf32*z
    A=LinearOperator((N,N),matvec=mv32,dtype=np.float32)
    vals,vecs=eigsh(A,k=2,which='LA',tol=1e-6,maxiter=200)
    o=np.argsort(vals)[::-1]; vals=vals[o]; vecs=vecs[:,o]
    lam0=float(vals[0])
    # refine phi_0 in float64 by a few applications
    phi=vecs[:,0].astype(np.float64); phi/=np.linalg.norm(phi)
    for _ in range(6):
        z=mv32(phi.astype(np.float32)).astype(np.float64); phi=z/np.linalg.norm(z)
    phi/=np.linalg.norm(phi)
    qbar=float(qv0@(phi*phi))
    v=qv0*phi-qbar*phi
    v-= (phi@v)*phi                # explicit deflation
    nv=np.linalg.norm(v); v/=nv
    P(" ")
    P("=== beta=%.2f === lam0=%.8e <q>=%.10f ||v||=%.6e lam1/lam0=%.8f [%.0fs]"%(beta,lam0,qbar,nv,vals[1]/vals[0],time.time()-ts))
    w=v.astype(np.float32); logn=0.0; prev=None
    for n in range(1,21):
        z=mv32(w); nz=float(np.linalg.norm(z))
        if nz<1e-30 or nz>1e30: P("  norm %.3e at n=%d stop"%(nz,n)); break
        w=(z/np.float32(nz)).astype(np.float32)
        w=w-np.float32(phi@w.astype(np.float64))*phi.astype(np.float32)   # deflate each step
        w=w/np.float32(np.linalg.norm(w))
        logn+=np.log(nz)
        ov=float(v.astype(np.float32)@w)
        a=(-logn-np.log(max(abs(ov),1e-300)))/n
        s="%.6f"%(a-prev) if prev is not None else ""
        P("  n=%-3d -ln|C|/n=%-14.8f localslope=%s"%(n,a,s))
        prev=a
    del Fh,Mf32,Mf64,phi,v,w,z
P(" ")
P("total %.0fs"%(time.time()-ts))
OUT.close()
