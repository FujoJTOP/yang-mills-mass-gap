import numpy as np, io, sys, time
from scipy.sparse.linalg import LinearOperator, eigsh
t0=time.time(); sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
print("EST PEAK: 1.2 GB")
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
def run(L,beta):
    NL,plaq,tp,n2=build(L); N=2**NL
    F=np.zeros(N,dtype=np.float64)
    for u0 in range(2**n2):
        u0d=[(u0//(2**s))%2 for s in range(n2)]
        d=np.zeros(NL)
        for (s1,s2,ll) in tp: d[ll]+= 1.0 if u0d[s1]==u0d[s2] else -1.0
        arr=np.ones(1)
        for ll in range(NL):
            n=arr.size; a=np.exp(beta*d[ll]); b=np.exp(-beta*d[ll])
            new=np.empty(2*n); new[:n]=arr*a; new[n:]=arr*b; arr=new
        F+=arr
    F=F.astype(np.float32)
    idx=np.arange(N,dtype=np.int64)
    Sig=np.zeros(N,dtype=np.float32)
    for pl in plaq:
        tot=np.zeros(N,dtype=np.int64)
        for l in pl: tot^=((idx>>l)&1)
        Sig+=1.0-2.0*tot.astype(np.float32)
    Mf=np.exp(-beta/2*(len(plaq)-Sig)).astype(np.float32); del Sig
    Fh=wht(F); del F
    def mv(v):
        z=wht((Mf*v).copy()); z*=Fh; z=wht(z); z/=N
        return Mf*z
    A=LinearOperator((N,N),matvec=mv,dtype=np.float32)
    vals,vecs=eigsh(A,k=1,which='LA',tol=1e-6,maxiter=100)
    lam0=float(vals[0]); phi=vecs[:,0].astype(np.float64); phi/=np.linalg.norm(phi)
    tot=np.zeros(N,dtype=np.int64)
    for l in plaq[0]: tot^=((idx>>l)&1)
    qv=(1.0-2.0*tot).astype(np.float64)
    qbar=float(qv@(phi*phi))
    v=qv*phi-qbar*phi; v/=np.linalg.norm(v)
    w=v.astype(np.float32); Cs=[]
    for n in range(1,16):
        w=mv(w)/lam0; C=float(v.astype(np.float32)@w); Cs.append(C)
        if time.time()-t0>235: break
    sl=[]
    for i in range(1,len(Cs)):
        if abs(Cs[i])>1e-300 and abs(Cs[i-1])>1e-300:
            sl.append(np.log(abs(Cs[i-1])/abs(Cs[i])))
    return lam0,qbar,len(v),Cs,sl
for L in [(2,1,1),(2,2,2)]:
    lam0,qb,nv,Cs,sl=run(L,1.0)
    print("  L=%s beta=1.0  lam0=%.6e  <q>=%.8f"%(str(L),lam0,qb))
    print("    local slopes -ln(C_n/C_{n+1}): %s"%(" ".join("%.3f"%x for x in sl)))
    print("    (elapsed %.0fs)"%(time.time()-t0))
