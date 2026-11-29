import numpy as np, io, sys, time
from scipy.sparse.linalg import LinearOperator, eigsh
t0=time.time(); sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
print("EST PEAK: 2.5 GB")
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
    a=a.copy()
    while h<n:
        a=a.reshape(-1,2,h)
        x=a[:,0,:].copy(); y=a[:,1,:].copy()
        a[:,0,:]=x+y; a[:,1,:]=x-y
        a=a.reshape(-1); h*=2
    return a
L=(2,2,2); beta=0.5
NL,plaq,tp,n2=build(L); N=2**NL
F=np.load("research/cf/F_222_b0.5.npy")
idx=np.arange(N,dtype=np.int64)
Sig=np.zeros(N)
for pl in plaq:
    tot=np.zeros(N,dtype=np.int64)
    for l in pl: tot^=((idx>>l)&1)
    Sig+=1.0-2.0*tot
del idx
Mf=np.exp(-beta/2*(len(plaq)-Sig)); del Sig
print("  Fh ...")
Fh=wht(F); del F
print("  Fh done %.0fs"%(time.time()-t0))
def mv(v):
    g=Mf*v
    z=wht(g)
    z=z*Fh
    z=wht(z)/N
    return Mf*z
A=LinearOperator((N,N),matvec=mv,dtype=np.float64)
print("  lanczos ...")
vals,vecs=eigsh(A,k=6,which='LA',tol=1e-6,maxiter=200)
o=np.argsort(vals)[::-1]; vals=vals[o]; vecs=vecs[:,o]
print("  top eigenvalues (normalised):")
for k in range(6):
    print("    k=%d  lam/lam0=%.12f"%(k,vals[k]/vals[0]))
phi=vecs[:,0]; phi/=np.linalg.norm(phi)
pl=plaq[0]; tot=np.zeros(N,dtype=np.int64)
for l in pl: tot^=((np.arange(N,dtype=np.int64)>>l)&1)
qv=1.0-2.0*tot
for k in range(1,6):
    print("    |<phi_%d|q|phi_0>|^2 = %.6e"%(k,(vecs[:,k]@(qv*phi))**2))
print("  elapsed %.0fs"%(time.time()-t0))
