import numpy as np, io, sys, itertools
from math import comb
from scipy.sparse.linalg import LinearOperator, eigsh
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_crosscheck_L3.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
def wht(a):
    n=a.size; h=1
    while h<n:
        v=a.reshape(-1,2,h); t=v[:,0,:]-v[:,1,:]; v[:,0,:]+=v[:,1,:]; v[:,1,:]=t; h*=2
    return a
d_s=2; L=3; ns=L**d_s; NL=d_s*ns; N=1<<NL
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
    for (a,b) in itertools.combinations(range(d_s),2):
        e1=[0]*d_s; e2=[0]*d_s; e1[a]=1; e2[b]=1
        plaq.append([lid(xs,a),lid(tuple(np.add(xs,e1)),b),lid(xs,b),lid(tuple(np.add(xs,e2)),a)])
assert NL==d_s*L**d_s and len(plaq)==comb(d_s,2)*L**d_s and len(tp)==NL
P("dimcheck (CLAUDE.md 7.7): d_s=%d L=%d -> NL=%d plaq=C(2,2)*%d=%d tp=%d N=%d"%(
    d_s,L,NL,L**d_s,len(plaq),len(tp),N))
P("EST PEAK: ~0.9 GB")
beta=0.5
ii=np.arange(N,dtype=np.int64)
F=np.zeros(N)
for u0 in range(1<<ns):
    u0d=[(u0>>s)&1 for s in range(ns)]
    d=np.zeros(NL)
    for xs in sites:
        for a in range(d_s):
            y=list(xs); y[a]=(xs[a]+1)%L
            d[lid(xs,a)]+= 1.0 if u0d[idx[tuple(xs)]]==u0d[idx[tuple(y)]] else -1.0
    arr=np.ones(1)
    for ll in range(NL):
        nn=arr.size; a1=np.exp(beta*d[ll]); b1=np.exp(-beta*d[ll])
        new=np.empty(2*nn); new[:nn]=arr*a1; new[nn:]=arr*b1; arr=new
    F+=arr
Fh=wht(F); del F
Q=np.zeros(N)
for pl in plaq:
    t=np.zeros(N,dtype=np.int64)
    for l in pl: t^=((ii>>l)&1)
    Q+=1.0-2.0*t.astype(np.float64); del t
Q/=len(plaq); del ii
Mf=np.exp(-beta/2*(len(plaq)-Q*len(plaq)))
BUF=np.empty(N)
def Tfull(v):
    np.multiply(Mf,v,out=BUF)
    wht(BUF); np.multiply(BUF,Fh,out=BUF); wht(BUF)
    np.multiply(BUF,1.0/N,out=BUF)
    return Mf*BUF
A=LinearOperator((N,N),matvec=Tfull,dtype=np.float64)
P("  running eigsh on full T (N=%d), k=4 ncv=24 ..."%N)
vals=eigsh(A,k=4,which='LA',ncv=24,tol=1e-12,maxiter=2000,return_eigenvectors=False)
vals=np.sort(vals)[::-1]
P("  full-T top-4 = %s"%(" ".join("%.12f"%(x/vals[0]) for x in vals)))
P("  => full-T  lam1/lam0 = %.12f  (m = %.10f)"%(vals[1]/vals[0],-np.log(vals[1]/vals[0])))
P("")
P("  block method said: lam1/lam0 = 0.1522707606 (m = 1.8820950230)")
P("  CF157 said       : lam1/lam0 = 0.18986051   (m = 1.6614656163)")
P("")
P("  => block method matches full T ? %s"%("YES" if abs(vals[1]/vals[0]-0.1522707606)<1e-6 else "NO"))
OUT.close()
