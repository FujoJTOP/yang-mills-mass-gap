import numpy as np, io, sys, itertools
from math import comb
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_debug_wsym.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
def wht(a):
    a=a.copy(); n=a.size; h=1
    while h<n:
        v=a.reshape(-1,2,h); t=v[:,0,:]-v[:,1,:]; v[:,0,:]+=v[:,1,:]; v[:,1,:]=t; h*=2
    return a
d_s=2; L=2; ns=L**d_s; NL=d_s*ns; N=1<<NL
assert NL==8 and comb(2,2)*ns==4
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
    e1=(1,0); e2=(0,1)
    plaq.append([lid(xs,0),lid(tuple(np.add(xs,e1)),1),lid(xs,1),lid(tuple(np.add(xs,e2)),0)])
P("dimcheck: d_s=2 L=2 -> NL=%d plaq=%d tp=%d N=%d"%(NL,len(plaq),len(tp),N))
beta=0.5
ii=np.arange(N,dtype=np.int64)
F=np.zeros(N)
for u0 in range(1<<ns):
    u0d=[(u0>>s)&1 for s in range(ns)]
    d=np.zeros(NL)
    for (s1,s2,ll) in tp: d[ll]+= 1.0 if u0d[s1]==u0d[s2] else -1.0
    arr=np.ones(1)
    for ll in range(NL):
        nn=arr.size; a=np.exp(beta*d[ll]); b=np.exp(-beta*d[ll])
        new=np.empty(2*nn); new[:nn]=arr*a; new[nn:]=arr*b; arr=new
    F+=arr
Fh=wht(F)
Q=np.zeros(N)
for pl in plaq:
    t=np.zeros(N,dtype=np.int64)
    for l in pl: t^=((ii>>l)&1)
    Q+=1.0-2.0*t.astype(np.float64); del t
Q/=len(plaq); del ii
Mf=np.exp(-beta/2*(len(plaq)-Q*len(plaq)))
mh=wht(Mf)/N
chi=np.zeros((N,N))
for S in range(N):
    chi[:,S]=np.array([(-1.0)**(bin(u&S).count("1")%2) for u in range(N)])
# sanity: wht equals chi^T @ a
a=np.random.default_rng(1).normal(size=N)
P("sanity: max|wht(a) - chi^T a| = %.3e"%np.max(np.abs(wht(a.copy())-chi.T@a)))
P("sanity: max|chi^T chi - N I| = %.3e"%np.max(np.abs(chi.T@chi-N*np.eye(N))))
P("sanity: max|Mf - chi@mh| = %.3e"%np.max(np.abs(Mf-chi@mh)))
P("sanity: max|F  - chi@Fh| = %.3e"%np.max(np.abs(F-chi@Fh)))
P("")
# brute force W for a chosen pair
for (S,Sp) in ((0,0),(0,15),(83,92)):
    # brute: (1/N) sum_{U,V} chi_S(U) Mf(U) F[U^V] Mf(V) chi_Sp(V)
    bf=0.0
    for U in range(N):
        for V in range(N):
            bf+= chi[U,S]*Mf[U]*F[U^V]*Mf[V]*chi[V,Sp]
    bf/=N
    # vectorized
    M=chi[:,S]*Mf
    Mv=(Mf*chi[:,Sp])
    # sum_{U,V} M[U] F[U^V] Mv[V]
    Fm=np.array([F[u^v] for u in range(N) for v in range(N)]).reshape(N,N)
    vv=(M@Fm@Mv)/N
    # formula
    tot=0.0
    for B in range(N):
        if abs(mh[B])<1e-14: continue
        tot+= mh[S^Sp^B]*mh[B]*Fh[S^B]
    P("S=%-3d Sp=%-3d : brute=%.10e  vectorized=%.10e  formula=%.10e  ratios: %.6f / %.6f"%(
        S,Sp,bf,vv,tot, tot/bf if bf!=0 else 0, vv/bf if bf!=0 else 0))
    del Fm
OUT.close()
