import numpy as np, io, sys, itertools, time, gc
from math import comb
from scipy.sparse.linalg import LinearOperator, eigsh
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_qrate_ds3.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): d_s=3, L=2 -> NL=24 ; plaq=24 ; tp=24")
d_s=3; L=2; ns=L**d_s; NL=d_s*ns; N=1<<NL
assert NL==24 and comb(3,2)*ns==24
P("EST PEAK: ~2.0 GB during eigsh (Q released, ncv=6)")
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
assert len(plaq)==24 and len(tp)==24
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
Fh=wht(F); del F, ii
Q=buildQ()
Mf=np.exp(-beta/2*(len(plaq)-Q*len(plaq)))
del Q; gc.collect()
P("  memory freed: Q released, starting eigsh")
BUF=np.empty(N,dtype=np.float64)
def Tfull(v):
    np.multiply(Mf,v,out=BUF)
    wht(BUF); np.multiply(BUF,Fh,out=BUF); wht(BUF)
    np.multiply(BUF,1.0/N,out=BUF)
    return Mf*BUF
A=LinearOperator((N,N),matvec=Tfull,dtype=np.float64)
ts=time.time()
vals,vecs=eigsh(A,k=5,which='LA',ncv=6,tol=1e-6,maxiter=150)
P("eigsh done [%.0fs]"%(time.time()-ts))
o=np.argsort(vals)[::-1]; vals=vals[o]; vecs=vecs[:,o]
P("")
P("  top-5 ev ratios : "+" ".join("%.10f"%(x/vals[0]) for x in vals))
p0=vecs[:,0].copy(); p0/=np.linalg.norm(p0)
Q=buildQ()
Z=float((p0*p0).sum()); mq=float((p0*p0*Q).sum())/Z
P("  <q> = %.12f   Var(q) = %.10e"%(mq,float((p0*p0*Q*Q).sum())/Z-mq*mq))
w=p0*Q
P("")
P("  %-4s %-16s %-18s %-18s"%("i","lam/lam0","a_i","a_i^2"))
A2=[]
for i in range(5):
    ai=float(w@vecs[:,i]); A2.append(ai*ai)
    P("  %-4d %-16.10f %-18.6e %-18.6e"%(i,vals[i]/vals[0],ai,ai*ai))
first=None
for i in range(1,5):
    if A2[i]>1e-20: first=i; break
P("")
if first is not None:
    P("  first q-coupled index = %d ; m_q = %.6f"%(first,-np.log(vals[first]/vals[0])))
else:
    P("  no q-coupled index in top 5 (q couples deeper)")
P("")
P("  reference (d_s=2, beta=0.7): m_q(L=2)=2.303780, m_q(L=3)=1.478157")
OUT.close()
