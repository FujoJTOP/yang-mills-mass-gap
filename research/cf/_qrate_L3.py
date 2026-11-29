import numpy as np, io, sys, itertools, time
from math import comb
from scipy.sparse.linalg import LinearOperator, eigsh
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_qrate_L3.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
def setup(d_s,L):
    ns=L**d_s; NL=d_s*ns; N=1<<NL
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
    assert NL==d_s*L**d_s and len(plaq)==comb(d_s,2)*ns and len(tp)==NL
    return ns,NL,N,sites,idx,lid,tp,plaq
def wht(a):
    a=a.copy(); n=a.size; h=1
    while h<n:
        v=a.reshape(-1,2,h); t=v[:,0,:]-v[:,1,:]; v[:,0,:]+=v[:,1,:]; v[:,1,:]=t; h*=2
    return a
def build(d_s,L,beta):
    ns,NL,N,sites,idx,lid,tp,plaq=setup(d_s,L)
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
    Fh=wht(F); del F
    Q=np.zeros(N)
    for pl in plaq:
        t=np.zeros(N,dtype=np.int64)
        for l in pl: t^=((ii>>l)&1)
        Q+=1.0-2.0*t.astype(np.float64); del t
    Q/=len(plaq)
    Mf=np.exp(-beta/2*(len(plaq)-Q*len(plaq)))
    return Fh,Mf,Q,N,NL,ns,len(plaq)
P("dimcheck: d_s=2 ; L=2 -> NL=8,N=256 ; L=3 -> NL=18,N=262144")
for L in (2,3):
    ns,NL,N,*_=setup(2,L)
    P("  L=%d : NL=%d N=%d  (memory per vector %.1f MB)"%(L,NL,N,N*8/1e6))
P("")
for L in (2,3):
    P("=== L=%d ==="%L)
    for beta in (0.7,):
        Fh,Mf,Q,N,NL,ns,npl=build(2,L,beta)
        def Tfull(v):
            z=wht(Mf*v); z*=Fh; z=wht(z); z*=1.0/N
            return Mf*z
        A=LinearOperator((N,N),matvec=Tfull,dtype=np.float64)
        kk=8 if N>10000 else 8
        vals,vecs=eigsh(A,k=kk,which='LA',ncv=min(2*kk+4,30),tol=1e-10,maxiter=600)
        o=np.argsort(vals)[::-1]; vals=vals[o]; vecs=vecs[:,o]
        P("  beta=%.2f  top-%d ev ratios: %s"%(beta,kk," ".join("%.10f"%(x/vals[0]) for x in vals)))
        p0=vecs[:,0]; p2=p0*p0; mq0=float((p2*Q).sum())
        P("     w_i for i=0..%d : %s"%(kk-1," ".join("%.2e"%((float((p2*Q*vecs[:,i]).sum())-mq0*float((p2*vecs[:,i]).sum()))**2) for i in range(kk))))
        P("     Var(Q)=%.6e"%float((p2*Q*Q).sum()-mq0*mq0))
        del A,vecs,Fh,Mf,Q
    P("")
P("=== reading ===")
P("  if L=3 also has a top degeneracy larger than L=2, the q-sector gap must be read past it.")
P("  the q-weight column shows how far down q couples.")
OUT.close()
