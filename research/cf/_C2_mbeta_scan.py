import numpy as np, io, sys, time
from scipy.sparse.linalg import LinearOperator, eigsh
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_C2_mbeta_scan.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): NL=d_s*L^d_s=3*8=24 ; plaq=C(3,2)*L^3=24 ; tp=24 ; d*L^d=4*16=64 (NOT exponentiated)")
P("EST PEAK: ~1.0 GB (Fh+Mf+phi+O+temps)")
d_s=3; L=2; n2=L**d_s; NL=d_s*n2
from math import comb
assert NL==24 and comb(d_s,2)*n2==24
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
P("  len(plaq)=%d  len(tp)=%d  NL=%d"%(len(plaq),len(tp),NL))
def wht(a):
    n=a.size; h=1
    while h<n:
        v=a.reshape(-1,2,h); t=v[:,0,:]-v[:,1,:]; v[:,0,:]+=v[:,1,:]; v[:,1,:]=t; h*=2
    return a
N=2**NL
idx=np.arange(N,dtype=np.int64)
Q=np.zeros(N,dtype=np.float64)
for pl in plaq:
    t=np.zeros(N,dtype=np.int64)
    for l in pl: t^=((idx>>l)&1)
    Q+=1.0-2.0*t.astype(np.float64); del t
Q/=len(plaq)
del idx
def build(beta):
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
    ii=np.arange(N,dtype=np.int64)
    for pl in plaq:
        t=np.zeros(N,dtype=np.int64)
        for l in pl: t^=((ii>>l)&1)
        qq=1.0-2.0*t.astype(np.float64); del t
        Mf*=np.exp(-beta/2*(1.0-qq)); del qq
    del ii
    return Fh, Mf
P("")
P("%-6s %-18s %-14s %-14s %-14s %-12s"%("beta","lambda0","Var(O)","c(0)","c(1)/c(0)","r(1)"))
phi=None; prev=None
betas=[0.4,0.6,0.8,1.0,1.2,1.4]
for beta in betas:
    ts=time.time()
    Fh,Mf=build(beta)
    def Tfull(v):
        z=wht(Mf*v); z*=Fh; z=wht(z); z*=1.0/N
        return Mf*z
    A=LinearOperator((N,N),matvec=Tfull,dtype=np.float64)
    if phi is None:
        vals,vecs=eigsh(A,k=1,which='LA',ncv=4,tol=1e-6,maxiter=200)
    else:
        vals,vecs=eigsh(A,k=1,which='LA',ncv=4,tol=1e-6,maxiter=200,v0=phi)
    lam0=float(vals[0]); phi=vecs[:,0].copy(); del vecs
    phi/=np.linalg.norm(phi)
    del A, Fh, Mf
    p2=phi*phi; Z=float(p2.sum())
    mq=float((p2*Q).sum())/Z
    var=float((p2*Q*Q).sum())/Z-mq*mq
    Ob=Q-mq
    nrm=float((p2*phi*phi).sum()); ov=float((p2*phi*Ob).sum())
    operp=Ob-(ov/nrm)*phi
    Fh,Mf=build(beta)
    def Tfull2(v):
        z=wht(Mf*v); z*=Fh; z=wht(z); z*=1.0/N
        return Mf*z
    def Ttil(f): return Tfull2(phi*f)/np.where(np.abs(phi)>1e-300,phi,1.0)
    u=Ttil(operp)/lam0
    c0=float((p2*operp*operp).sum())
    c1=float((p2*operp*u).sum())
    P("%-6.2f %-18.6e %-14.4e %-14.4e %-14.6e %-12.4f"%(beta,lam0,var,c0,c1/c0,-np.log(c1/c0)))
    del Fh,Mf,u,operp,Ob,p2
P("")
P("=== reading ===")
P("  r(1) = -ln(c(1)/c(0)) is the first effective mass; it is comparable across beta.")
P("  C-2 condition (2) needs m(beta) bounded below by a beta-independent constant.")
P("  if r(1) is increasing in beta over this range, then m >= m(0.4) > 0 on it.")
OUT.close()
