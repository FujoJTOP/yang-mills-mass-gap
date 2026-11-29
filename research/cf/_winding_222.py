import numpy as np, io, sys, time
from scipy.sparse.linalg import LinearOperator, eigsh
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_winding_222.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): NL=3*2^3=24 ; plaq=C(3,2)*8=24 ; tp=24 ; d*L^d=64 (NOT exponentiated)")
P("EST PEAK: ~1.4 GB (Fh+Mf+6 Lanczos+observables)")
d_s=3; L=2; n2=L**d_s; NL=d_s*n2
from math import comb
assert NL==24 and comb(3,2)*n2==24
def sid(x,y,z): return (x*L+y)*L+z
def lid(x,y,z,d): return d*n2+sid(x%L,y%L,z%L)
plaq=[]
for x in range(L):
    for y in range(L):
        for z in range(L):
            for (a,b) in ((0,1),(0,2),(1,2)):
                e1=[0,0,0]; e2=[0,0,0]; e1[a]=1; e2[b]=1
                plaq.append([lid(x,y,z,a),lid(x+e1[0],y+e1[1],z+e1[2],b),
                             lid(x,y,z,b),lid(x+e2[0],y+e2[1],z+e2[2],a)])
tp=[]
for x in range(L):
    for y in range(L):
        for z in range(L):
            for d,dd in enumerate(((1,0,0),(0,1,0),(0,0,1))):
                tp.append((sid(x,y,z),sid((x+dd[0])%L,(y+dd[1])%L,(z+dd[2])%L),lid(x,y,z,d)))
def wht(a):
    n=a.size; h=1
    while h<n:
        v=a.reshape(-1,2,h); t=v[:,0,:]-v[:,1,:]; v[:,0,:]+=v[:,1,:]; v[:,1,:]=t; h*=2
    return a
N=2**NL; ii=np.arange(N,dtype=np.int64)
def lbit(l): return 1.0-2.0*((ii>>l)&1).astype(np.float64)
Pz=np.zeros(N); Px=np.zeros(N); Py=np.zeros(N); QQ=np.zeros(N)
for x in range(L):
    for y in range(L):
        # P_z(x,y) = U_2(x,y,0)*U_2(x,y,1)  (winding in z, L_z=2)
        Pz+=lbit(lid(x,y,0,2))*lbit(lid(x,y,1,2))
        # P_x(y,z) = U_0(0,y,z)*U_0(1,y,z)
        Px+=lbit(lid(0,y,0,0))*lbit(lid(1,y,0,0))
        # P_y(x,z) = U_1(x,0,z)*U_1(x,1,z)
        Py+=lbit(lid(x,0,0,1))*lbit(lid(x,1,0,1))
for pl in plaq:
    QQ+=lbit(pl[0])*lbit(pl[1])*lbit(pl[2])*lbit(pl[3])
QQ/=len(plaq)
beta=1.0
F=np.zeros(N,dtype=np.float64)
for u0 in range(2**n2):
    u0d=[(u0//(2**s))%2 for s in range(n2)]
    d=np.zeros(NL)
    for (s1,s2,ll) in tp: d[ll]+= 1.0 if u0d[s1]==u0d[s2] else -1.0
    arr=np.ones(1)
    for ll in range(NL):
        nn=arr.size; a=np.exp(beta*d[ll]); b=np.exp(-beta*d[ll])
        new=np.empty(2*nn); new[:nn]=arr*a; new[nn:]=arr*b; arr=new
    F+=arr
Fh=wht(F); del F
Mf=np.ones(N,dtype=np.float64)
for pl in plaq:
    t=np.zeros(N,dtype=np.int64)
    for l in pl: t^=((ii>>l)&1)
    qq=1.0-2.0*t.astype(np.float64); del t
    Mf*=np.exp(-beta/2*(1.0-qq)); del qq
del ii
def Tfull(v):
    z=wht(Mf*v); z*=Fh; z=wht(z); z*=1.0/N
    return Mf*z
A=LinearOperator((N,N),matvec=Tfull,dtype=np.float64)
ts=time.time()
vals,vecs=eigsh(A,k=2,which='LA',ncv=6,tol=1e-10,maxiter=400)
P("eigsh done [%.0fs]  lambda_0=%.10e  lambda_1/lambda_0=%.12f"%(time.time()-ts,vals[1],vals[1]/vals[0]))
o=np.argsort(vals)[::-1]; vals=vals[o]; vecs=vecs[:,o]
ph0=vecs[:,0]/np.linalg.norm(vecs[:,0]); ph1=vecs[:,1]/np.linalg.norm(vecs[:,1])
P("")
P("2x2 matrix <phi_a|O|phi_b> for the degenerate pair:")
P("%-24s %-16s %-16s %-16s %-16s"%("observable","M00","M11","M01","|M01|/|M00|"))
for name,O in (("P_z (z-winding)",Pz),("P_x (x-winding)",Px),("P_y (y-winding)",Py),
               ("sum q_P",QQ*len(plaq)),("q_0",None)):
    if O is None:
        t=np.zeros(N,dtype=np.int64)
        for l in plaq[0]: t^=((np.arange(N)>>l)&1)
        O=1.0-2.0*t.astype(np.float64)
    M00=float(ph0@(O*ph0)); M11=float(ph1@(O*ph1)); M01=float(ph0@(O*ph1))
    P("%-24s %-16.6e %-16.6e %-16.6e %-16.6e"%(name,M00,M11,M01,abs(M01)/max(abs(M00),1e-300)))
P("")
P("=== reading ===")
P("  if |M01| is significantly nonzero for a winding observable, the degenerate pair is mixed")
P("  by that winding sector => the top degeneracy IS the winding/toron degeneracy.")
P("  for (2,2,2) L_z=2 so P_z is a genuine two-link Polyakov loop.")
OUT.close()
