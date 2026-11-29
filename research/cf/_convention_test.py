import numpy as np, io, sys, itertools, time
from math import comb
from scipy.sparse.linalg import LinearOperator, eigsh
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_convention_test.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
def wht(a):
    n=a.size; h=1
    while h<n:
        v=a.reshape(-1,2,h); t=v[:,0,:]-v[:,1,:]; v[:,0,:]+=v[:,1,:]; v[:,1,:]=t; h*=2
    return a
def reduce_basis(vecs):
    piv={}
    for v in vecs:
        x=v
        for p in sorted(piv,reverse=True):
            if (x>>p)&1: x^=piv[p]
        if x: piv[x.bit_length()-1]=x
    return [piv[k] for k in sorted(piv,reverse=True)]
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
    assert NL==d_s*L**d_s and len(plaq)==comb(d_s,2)*L**d_s and len(tp)==NL
    return ns,NL,N,sites,idx,lid,tp,plaq
def tops(d_s,L,beta,convention):
    ns,NL,N,sites,idx,lid,tp,plaq=setup(d_s,L)
    def ms(pl):
        m=0
        for l in pl: m^=(1<<l)
        return m
    SP=[ms(pl) for pl in plaq]
    sb=reduce_basis(SP); M=len(sb); MS=1<<M
    spanlist=[0]*MS
    for j in range(1,MS):
        lb=j&-j; spanlist[j]=spanlist[j^lb]^sb[lb.bit_length()-1]
    ii=np.arange(N,dtype=np.int64)
    qsum=np.zeros(N); tsum=np.zeros(N)
    for pl in plaq:
        t=np.zeros(N,dtype=np.int64)
        for l in pl: t^=((ii>>l)&1)
        tsum+=t.astype(np.float64)
        qsum+=1.0-2.0*t.astype(np.float64)
        del t
    del ii
    nP=len(plaq)
    if convention=='correct':
        Mf=np.exp(-beta/2*(nP-qsum))
    else:
        Mf=np.exp(-beta*(nP-tsum))
    del qsum,tsum
    mh=wht(Mf)/N; del Mf
    a=np.array([mh[x] for x in spanlist]); del mh
    tau=np.tanh(beta)
    A=np.zeros((ns,NL),dtype=np.int64)
    for v,xs in enumerate(sites):
        for d in range(d_s):
            A[v,lid(xs,d)]^=1
            z=list(xs); z[d]=(xs[d]-1)%L
            A[v,lid(z,d)]^=1
    Mw=A.copy()%2; piv=[]; r=0
    for c in range(NL):
        p=None
        for i in range(r,ns):
            if Mw[i,c]==1: p=i; break
        if p is None: continue
        Mw[[r,p]]=Mw[[p,r]]
        for i in range(ns):
            if i!=r and Mw[i,c]==1: Mw[i]=(Mw[i]+Mw[r])%2
        piv.append(c); r+=1
    free=[c for c in range(NL) if c not in piv]
    kb=[]
    for fc in free:
        v=np.zeros(NL,dtype=np.int64); v[fc]=1
        for i,pc in enumerate(piv):
            if Mw[i,fc]==1: v[pc]^=1
        kb.append(int(sum(int(v[l])<<l for l in range(NL))))
    kern=set()
    for cv in itertools.product([0,1],repeat=len(kb)):
        v=0
        for i,c in enumerate(cv):
            if c: v^=kb[i]
        kern.add(v)
    seen=set(); cosets=[]
    for s in sorted(kern):
        if s in seen: continue
        c=tuple(sorted([s^x for x in spanlist])); cosets.append(c); seen|=set(c)
    popc=[bin(x).count("1") for x in range(N)]
    T_=[]
    for c in cosets:
        rep=c[0]
        f=np.array([tau**popc[rep^x] for x in spanlist])
        def mv(v,a=a,f=f):
            g=wht(wht(a.copy())*wht(v.copy()))/MS
            return wht(wht(a.copy())*wht(f*g))/MS
        op=LinearOperator((MS,MS),matvec=mv,dtype=np.float64)
        ev=eigsh(op,k=6,which='LA',ncv=20,tol=1e-12,maxiter=600,return_eigenvectors=False)
        T_.append(np.sort(ev)[::-1])
    lam0=T_[0][0]
    b0=T_[0]/lam0
    mu=np.sort(np.array([s[0] for s in T_])/lam0)[::-1]
    return b0,mu
P("dimcheck: d_s=2 L=2 / L=3 ; d_s=3 L=2  (CLAUDE.md 7.7 - all printed below)")
P("")
for (d_s,L,beta,ref) in ((2,2,0.5,"CF157/full-T: lam1/lam0=0.3605161098"),
                         (2,3,0.5,"full-T: lam1/lam0=0.189860513420"),
                         (3,2,0.7,"CF154/full-T: lam1/lam0=0.983606859112")):
    ns,NL,N,_,_,_,_,plaq_=setup(d_s,L)
    P("--- d_s=%d L=%d beta=%.2f : NL=%d plaq=%d tp=%d N=%d ---"%(d_s,L,beta,NL,len(plaq_),NL,N))
    P("    reference %s"%ref)
    for conv in ('correct','wrong'):
        b0,mu=tops(d_s,L,beta,conv)
        P("    [%s] block0 top-6 = %s"%(conv," ".join("%.10f"%x for x in b0)))
        P("    [%s] sector tops  = %s"%(conv," ".join("%.10f"%x for x in mu)))
    P("")
P("=== VERDICT ===")
P("  the convention reproducing the full-T references is the correct one.")
OUT.close()
