import numpy as np, io, sys, time
from scipy.sparse.linalg import LinearOperator, eigsh
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_spatial_sweep.out","w",encoding="utf-8")
def P(s):
    OUT.write(s+"\n"); OUT.flush(); print(s)
P("EST PEAK: 2.0 GB   spatial covariance sweep on (2,2,2)")
def build(L):
    Lx,Ly,Lz=L; n2=Lx*Ly*Lz
    def sid(x,y,z): return (x*Ly+y)*Lz+z
    def lid(x,y,z,d): return d*n2+sid(x%Lx,y%Ly,z%Lz)
    NL=3*n2; plaq=[]; pmeta=[]
    for x in range(Lx):
        for y in range(Ly):
            for z in range(Lz):
                for (a,b) in ((0,1),(0,2),(1,2)):
                    e1=[0,0,0]; e2=[0,0,0]; e1[a]=1; e2[b]=1
                    plaq.append([lid(x,y,z,a),lid(x+e1[0],y+e1[1],z+e1[2],b),
                                 lid(x,y,z,b),lid(x+e2[0],y+e2[1],z+e2[2],a)])
                    pmeta.append((sid(x,y,z),a,b,x,y,z))
    tp=[]
    for x in range(Lx):
        for y in range(Ly):
            for z in range(Lz):
                for d,dd in enumerate(((1,0,0),(0,1,0),(0,0,1))):
                    tp.append((sid(x,y,z),sid((x+dd[0])%Lx,(y+dd[1])%Ly,(z+dd[2])%Lz),lid(x,y,z,d)))
    return NL,plaq,tp,n2,pmeta
def wht(a):
    n=a.size; h=1
    while h<n:
        v=a.reshape(-1,2,h); x=v[:,0,:].copy(); y=v[:,1,:].copy()
        v[:,0,:]=x+y; v[:,1,:]=x-y; h*=2
    return a
L=(2,2,2); NL,plaq,tp,n2,pmeta=build(L); N=2**NL
idx=np.arange(N,dtype=np.int64)
# signed plaquette arrays are recomputed per chunk; keep the link bits
P("N=%d n_plaq=%d"%(N,len(plaq)))
CH=2**20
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
    Sig=np.zeros(N,dtype=np.float32)
    for pl in plaq:
        t=np.zeros(N,dtype=np.int64)
        for l in pl: t^=((idx>>l)&1)
        Sig+=1.0-2.0*t.astype(np.float32)
    Mf=np.exp(-beta/2*(len(plaq)-Sig)).astype(np.float32); del Sig
    Fh=wht(F.copy()); del F
    def mv(v):
        z=wht((Mf*v).copy()); z*=Fh; z=wht(z); z*=np.float32(1.0/N)
        return Mf*z
    A=LinearOperator((N,N),matvec=mv,dtype=np.float32)
    vals,vecs=eigsh(A,k=1,which='LA',tol=1e-6,maxiter=150)
    lam0=float(vals[0]); phi=vecs[:,0].astype(np.float64)
    phi/=np.linalg.norm(phi); del vecs,Fh,Mf
    probs=(phi*phi).astype(np.float64); del phi
    nP=len(plaq); means=np.zeros(nP); pair=np.zeros((nP,nP))
    for s in range(0,N,CH):
        e=min(s+CH,N); ic=idx[s:e]
        Q=np.empty((e-s,nP),dtype=np.float64)
        for a,pl in enumerate(plaq):
            t=np.zeros(e-s,dtype=np.int64)
            for l in pl: t^=((ic>>l)&1)
            Q[:,a]=1.0-2.0*t.astype(np.float64)
        w=probs[s:e]
        means+=Q.T@w
        pair+=(Q*w[:,None]).T@Q
        del Q
    cov=pair-np.outer(means,means)
    P(" ")
    P("=== beta=%.2f ===  lam0=%.6e  <q>=%.12f  Var=%.6e  [%.0fs]"%(beta,lam0,means.mean(),cov[0,0],time.time()-ts))
    P("    sum_{A,B} Cov = %.8e   => chi_L = %.8e"%(cov.sum(),cov.sum()/9.0))
    # distances from site 0 plaquette idx0 (plane xy at site0=(0,0,0))
    for a in range(nP):
        s,pa,pb,px,py,pz=pmeta[a]
        if s==0 and (pa,pb)==(0,1): continue
        dx=(px-0)%2; dy=(py-0)%2; dz=(pz-0)%2
        d=np.sqrt(dx*dx+dy*dy+dz*dz)
        P("    idx%-3d site%d plane%d-%d  disp=(%d,%d,%d) d=%.4f  Cov=%.6e  ratio=%.6e"%(
            a,s,pa,pb,dx,dy,dz,d,cov[0,a],cov[0,a]/cov[0,0]))
    del probs, cov
P(" ")
P("total %.0fs"%(time.time()-ts))
OUT.close()
