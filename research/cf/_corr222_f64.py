import numpy as np, io, sys, time
from scipy.sparse.linalg import LinearOperator, eigsh
t0=time.time(); sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
print("EST PEAK: 1.6 GB (float64 vectors: 134MB each)")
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
def wht64(a):
    n=a.size; h=1
    while h<n:
        v=a.reshape(-1,2,h); x=v[:,0,:].copy(); y=v[:,1,:].copy()
        v[:,0,:]=x+y; v[:,1,:]=x-y; h*=2
    return a
L=(2,2,2); beta=0.5
NL,plaq,tp,n2=build(L); N=2**NL
F=np.load("research/cf/F_222_b0.5.npy").astype(np.float32)
idx=np.arange(N,dtype=np.int64)
Sig=np.zeros(N,dtype=np.float32)
for pl in plaq:
    tot=np.zeros(N,dtype=np.int64)
    for l in pl: tot^=((idx>>l)&1)
    Sig+=1.0-2.0*tot.astype(np.float32)
Mf=np.exp(-beta/2*(len(plaq)-Sig)).astype(np.float32); del Sig
Fh=wht64(F.astype(np.float64)); del F
def mv(v):
    g=(Mf.astype(np.float64)*v)
    z=wht64(g); z*=Fh; z=wht64(z); z/=N
    return Mf.astype(np.float64)*z
A=LinearOperator((N,N),matvec=lambda v: mv(v).astype(np.float32),dtype=np.float32)
vals,vecs=eigsh(A,k=1,which='LA',tol=1e-7,maxiter=120)
lam0=float(vals[0]); phi=vecs[:,0].astype(np.float64); phi/=np.linalg.norm(phi)
tot=np.zeros(N,dtype=np.int64)
for l in plaq[0]: tot^=((idx>>l)&1)
qv=(1.0-2.0*tot).astype(np.float64); del tot
qbar=float(qv@(phi*phi))
v=qv*phi-qbar*phi; nv=np.linalg.norm(v); v/=nv
print("  beta=%.2f  lam0=%.8e  <q>=%.10f  ||v||=%.6e"%(beta,lam0,qbar,nv))
w=v.copy(); Cs=[]
for n in range(1,26):
    w=mv(w)/lam0; Cs.append(float(v@w))
    if time.time()-t0>235: break
print("  n   |C(n)|          local slope")
for n in range(len(Cs)):
    a=abs(Cs[n]); s=""
    if n>0 and abs(Cs[n-1])>1e-300 and a>1e-300: s="%.6f"%np.log(abs(Cs[n-1])/a)
    print("  %-3d %-16.6e %s"%(n+1,a,s))
print("  elapsed %.0fs"%(time.time()-t0))
