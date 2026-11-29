import numpy as np, io, sys, time
from scipy.sparse.linalg import LinearOperator, eigsh
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_mphys_222.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): NL=3*2^3=24 ; plaq=C(3,2)*8=24 ; tp=24 ; d*L^d=64 (NOT exponentiated)")
P("EST PEAK: ~1.5 GB (Fh+Mf+8 Lanczos+work)")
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
QQ=np.zeros(N,dtype=np.float64)
for pl in plaq:
    t=np.zeros(N,dtype=np.int64)
    for l in pl: t^=((ii>>l)&1)
    QQ+=1.0-2.0*t.astype(np.float64); del t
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
vals,vecs=eigsh(A,k=6,which='LA',ncv=8,tol=1e-6,maxiter=150)
P("eigsh done [%.0fs]"%(time.time()-ts))
o=np.argsort(vals)[::-1]; vals=vals[o]; vecs=vecs[:,o]
P("")
P("%-4s %-18s %-16s %-18s %-10s"%("i","lambda_i","lambda_i/lambda_0","<phi|sum q_P|phi>","even?"))
mq_sum=0.0
for i in range(6):
    v=vecs[:,i]; v=v/np.linalg.norm(v)
    p2=v*v
    ex=float((p2*QQ).sum())
    P("%-4d %-18.10e %-16.12f %-18.12f %-10s"%(i,vals[i],vals[i]/vals[0],ex,
        "EVEN" if abs(ex-0.9999)>1e-6 else "odd?"))
P("")
P("reference: <sum q_P> on the true ground state is close to 1 for beta=1")
P("  an EVEN eigenvector has <sum q_P> != 1 markedly; an ODD one has it equal to the")
P("  ground-state value to machine precision (exact decoupling, CF133).")
OUT.close()
