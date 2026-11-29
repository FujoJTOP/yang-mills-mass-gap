import numpy as np, io, sys, time
from scipy.sparse.linalg import LinearOperator, eigsh
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_spatial_corr222.out","w",encoding="utf-8")
def P(s):
    OUT.write(s+"\n"); OUT.flush(); print(s)
P("EST PEAK: 2.0 GB")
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
                    pmeta.append((sid(x,y,z),a,b))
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
L=(2,2,2); beta=1.0
NL,plaq,tp,n2,pmeta=build(L); N=2**NL
P("L=%s NL=%d N=%d n_plaq=%d beta=%.2f"%(str(L),NL,N,len(plaq),beta))
F=np.load("research/cf/F_222_b0.5.npy").astype(np.float32)
idx=np.arange(N,dtype=np.int64)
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
phi/=np.linalg.norm(phi); del vecs, Fh, Mf
P("lam0=%.6e  phi norm=%.15f"%(lam0,np.linalg.norm(phi)))
probs=(phi*phi).astype(np.float32); del phi
nP=len(plaq)
means=np.zeros(nP); pair=np.zeros((nP,nP))
CH=2**20
for s in range(0,N,CH):
    e=min(s+CH,N)
    ic=idx[s:e]
    Q=np.empty((e-s,nP),dtype=np.float32)
    for a,pl in enumerate(plaq):
        t=np.zeros(e-s,dtype=np.int64)
        for l in pl: t^=((ic>>l)&1)
        Q[:,a]=1.0-2.0*t.astype(np.float32)
    w=probs[s:e]
    means+=Q.T@w
    pair+= (Q*w[:,None]).T@Q
    del Q
P("chunks done")
cov=pair-np.outer(means,means)
np.save("research/cf/_spatial_cov_222.npy",cov)
P("")
P("spatial covariance  C(A,B)=<q_A q_B>-<q_A><q_B>   (beta=%.1f, L=(2,2,2))"%beta)
P("  site/orientation of each plaquette; 8 sites x 3 planes")
P("  %-3s %-10s %-8s"%("idx","site","plane"))
for a,(s,pa,pb) in enumerate(pmeta):
    P("  %-3d %-10d %d-%d"%(a,s,pa,pb))
P("")
P("  covariance matrix (rows = idx):")
P("      "+" ".join("%9d"%b for b in range(nP)))
for a in range(nP):
    P("  %-3d "%a+" ".join("%9.3e"%cov[a,b] for b in range(nP)))
P("")
P("  diagonal (variance) : "+" ".join("%.4e"%cov[a,a] for a in range(nP)))
P("  sum over all pairs  : %.6e"%cov.sum())
OUT.close()
