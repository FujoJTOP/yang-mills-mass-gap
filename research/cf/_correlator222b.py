import numpy as np, io, sys, time
from scipy.sparse.linalg import LinearOperator, eigsh
t0=time.time(); sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
print("EST PEAK: 1.0 GB")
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
Fh=wht(F); del F
def mv(v):
    z=wht((Mf*v).copy()); z*=Fh; z=wht(z); z/=N
    return Mf*z
A=LinearOperator((N,N),matvec=mv,dtype=np.float32)
vals,vecs=eigsh(A,k=1,which='LA',tol=1e-6,maxiter=100)
lam0=float(vals[0])
phi=vecs[:,0].astype(np.float64); phi/=np.linalg.norm(phi)
tot=np.zeros(N,dtype=np.int64)
for l in plaq[0]: tot^=((idx>>l)&1)
qv=(1.0-2.0*tot).astype(np.float64); del tot
qbar=float(qv@(phi*phi))
print("  lam0=%.10f   <q>=%.10f"%(lam0,qbar))
v=qv*phi-qbar*phi
nv=np.linalg.norm(v); v/=nv
print("  ||(q-<q>)phi_0|| = %.6e"%nv)
w=v.astype(np.float32); Cs=[]
for n in range(1,31):
    w=mv(w)/lam0                     # rescale by lam0 -> w = (T/lam0)^n v
    w=w.astype(np.float32)
    C=float(v.astype(np.float32)@w)  # <v,(T/lam0)^n v>
    Cs.append(C)
    if time.time()-t0>240: print("  TIME GUARD n=%d"%n); break
print("  n   |<v,(T/lam0)^n v>|   -ln|C|/n   (-ln|C|/n)+ln(lam0)")
for n,C in enumerate(Cs):
    a=abs(C)
    if a<1e-300: print("  %-3d %.4e  (underflow)"%(n+1,a)); continue
    r=-np.log(a)/(n+1)
    print("  %-3d %-18.6e %-12.6f %-12.6f"%(n+1,a,r,r+np.log(lam0)))
print("  elapsed %.0fs"%(time.time()-t0))
