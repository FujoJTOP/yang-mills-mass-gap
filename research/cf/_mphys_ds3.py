import numpy as np, io, sys, itertools, time, gc
from math import comb
from scipy.sparse.linalg import LinearOperator, eigsh
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_mphys_ds3.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): d_s=3, L=2 -> NL=24 ; plaq=C(3,2)*8=24 ; tp=24")
d_s=3; L=2; ns=L**d_s; NL=d_s*ns; N=1<<NL
assert NL==24 and comb(3,2)*ns==24
P("EST PEAK: ~1.2 GB (Q released during eigsh, k=3 ncv=5)")
sites=list(itertools.product(range(L),repeat=d_s))
idx={s:i for i,s in enumerate(sites)}
def lid(xs,a): return a*ns+idx[tuple(x%L for x in xs)]
tp=[]
for xs in sites:
    for a in range(d_s):
        y=list(xs); y[a]=(xs[a]+1)%L
        tp.append((idx[tuple(xs)],idx[tuple(y)],lid(xs,a)))
plaq=[]
for xs in sites:
    for (a,b) in ((0,1),(0,2),(1,2)):
        e1=[0]*d_s; e2=[0]*d_s; e1[a]=1; e2[b]=1
        plaq.append([lid(xs,a),lid(tuple(np.add(xs,e1)),b),lid(xs,b),lid(tuple(np.add(xs,e2)),a)])
P("  NL=%d plaq=%d tp=%d ns=%d N=%d"%(NL,len(plaq),len(tp),ns,N))
def wht(a):
    n=a.size; h=1
    while h<n:
        v=a.reshape(-1,2,h); t=v[:,0,:]-v[:,1,:]; v[:,0,:]+=v[:,1,:]; v[:,1,:]=t; h*=2
    return a
def buildQ():
    ii=np.arange(N,dtype=np.int64); Q=np.zeros(N)
    for pl in plaq:
        t=np.zeros(N,dtype=np.int64)
        for l in pl: t^=((ii>>l)&1)
        Q+=1.0-2.0*t.astype(np.float64); del t
    Q/=len(plaq); del ii
    return Q
beta=0.7
ii=np.arange(N,dtype=np.int64)
F=np.zeros(N,dtype=np.float64)
for u0 in range(1<<ns):
    u0d=[(u0>>s)&1 for s in range(ns)]
    d=np.zeros(NL)
    for (s1,s2,ll) in tp: d[ll]+= 1.0 if u0d[s1]==u0d[s2] else -1.0
    arr=np.ones(1)
    for ll in range(NL):
        nn=arr.size; a=np.exp(beta*d[ll]); b=np.exp(-beta*d[ll])
        new=np.empty(2*nn); new[:nn]=arr*a; new[nn:]=arr*b; arr=new
    F+=arr
Fh=wht(F); del F
Q=buildQ()
Mf=np.exp(-beta/2*(len(plaq)-Q*len(plaq)))
del Q; gc.collect()
P("  starting eigsh(k=3, ncv=5)")
BUF=np.empty(N)
def Tfull(v):
    np.multiply(Mf,v,out=BUF)
    wht(BUF); np.multiply(BUF,Fh,out=BUF); wht(BUF)
    np.multiply(BUF,1.0/N,out=BUF)
    return Mf*BUF
A=LinearOperator((N,N),matvec=Tfull,dtype=np.float64)
ts=time.time()
vals,vecs=eigsh(A,k=3,which='LA',ncv=5,tol=1e-6,maxiter=100)
P("eigsh done [%.0fs]"%(time.time()-ts))
o=np.argsort(vals)[::-1]; vals=vals[o]
P("")
P("  top-3 eigenvalues of T (d_s=3, L=2, beta=0.7):")
for i in range(3):
    P("     i=%d  lambda=%-20.10e  lam/lam0=%.12f"%(i,vals[i],vals[i]/vals[0]))
P("")
P("  m_phys = -ln(lam_2/lam_0) = %.8f"%(-np.log(vals[2]/vals[0])))
P("")
P("  REFERENCE:")
P("    d_s=2,L=2 : lam_2/lam_0 = 0.6978754504  => m_phys = %.8f"%(-np.log(0.6978754504)))
P("    d_s=2,L=3 : lam_2/lam_0 = 0.7250553384  => m_phys = %.8f"%(-np.log(0.7250553384)))
OUT.close()
