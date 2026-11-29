import numpy as np, io, sys, time
from scipy.sparse.linalg import LinearOperator, eigsh
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_qcorr_decay.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
NB=134217728
P("EST PEAK: %.2f GB  (Fh+Mf+phi+u+2 temps)"%(6*NB/1e9))
def build(L):
    Lx,Ly,Lz=L; n2=Lx*Ly*Lz
    def sid(x,y,z): return (x*Ly+y)*Lz+z
    def lid(x,y,z,d): return d*n2+sid(x%Lx,y%Ly,z%Lz)
    NL=3*n2; plaq=[]; tp=[]
    for x in range(Lx):
        for y in range(Ly):
            for z in range(Lz):
                for (a,b) in ((0,1),(0,2),(1,2)):
                    e1=[0,0,0]; e2=[0,0,0]; e1[a]=1; e2[b]=1
                    plaq.append([lid(x,y,z,a),lid(x+e1[0],y+e1[1],z+e1[2],b),
                                 lid(x,y,z,b),lid(x+e2[0],y+e2[1],z+e2[2],a)])
    for x in range(Lx):
        for y in range(Ly):
            for z in range(Lz):
                for d,dd in enumerate(((1,0,0),(0,1,0),(0,0,1))):
                    tp.append((sid(x,y,z),sid((x+dd[0])%Lx,(y+dd[1])%Ly,(z+dd[2])%Lz),lid(x,y,z,d)))
    return NL,plaq,tp,n2
def wht(a):
    n=a.size; h=1
    while h<n:
        v=a.reshape(-1,2,h); t=v[:,0,:]-v[:,1,:]; v[:,0,:]+=v[:,1,:]; v[:,1,:]=t; h*=2
    return a
L=(2,2,2); NL,plaq,tp,n2=build(L); N=2**NL
from math import comb
d_s=3
P("dimcheck: NL_space=%d  len(plaq)=%d (expect C(3,2)*8=24)  len(tp)=%d (expect 24)  d*L^d=%d (NOT exponentiated)"
  %(NL,len(plaq),len(tp),4*16))
assert NL==24 and len(plaq)==24 and len(tp)==24
beta=1.0
ts=time.time(); idx=np.arange(N,dtype=np.int64)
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
Fh=wht(F); del F
Mf=np.ones(N,dtype=np.float64)
for pl in plaq:
    t=np.zeros(N,dtype=np.int64)
    for l in pl: t^=((idx>>l)&1)
    q=1.0-2.0*t.astype(np.float64); del t
    Mf*=np.exp(-beta/2*(1.0-q)); del q
del idx
def Tfull(v):
    z=wht(Mf*v); z*=Fh; z=wht(z); z*=1.0/N
    return Mf*z
def mv(v): return Tfull(v)
A=LinearOperator((N,N),matvec=mv,dtype=np.float64)
vals,vecs=eigsh(A,k=1,which='LA',ncv=4,tol=1e-6,maxiter=200)
phi=vecs[:,0].copy(); del vecs
phi/=np.linalg.norm(phi)
P("  lambda0=%.10f  [%.0fs]"%(vals[0],time.time()-ts))
del A
# q for plaquette 0
idx=np.arange(N,dtype=np.int64)
t=np.zeros(N,dtype=np.int64)
for l in plaq[0]: t^=((idx>>l)&1)
q=1.0-2.0*t.astype(np.float64); del t, idx
p2=phi*phi
Z=float(p2.sum()); mq=float((p2*q).sum())/Z
var=float((p2*q*q).sum())/Z - mq*mq
P("  <q>=%.15f  Var=%.10e   (CF82 target 1.0599262333e-04)"%(mq,var))
def Ttilde(f):
    return Tfull(phi*f)/np.where(np.abs(phi)>1e-300,phi,1.0)
P("")
P("  t   <q0 qt>_c          r(t)=-ln(c(t)/c(0))/t")
u=q.copy(); c0=None
for tt in range(0,5):
    val=float((p2*q*u).sum())/Z - mq*mq
    if tt==0: c0=val
    if tt==0:
        P("  %-3d %-18.10e  ---"%(tt,val))
    else:
        r=-np.log(val/c0)/tt
        P("  %-3d %-18.10e  %.10f"%(tt,val,r))
    if tt<4: u=Ttilde(u)
P("")
P("  (CF86 rate law: r = 2n + 4|delta| with n=4,|delta|=1 => r=12 at leading order)")
P("  elapsed %.0fs"%(time.time()-ts))
OUT.close()
