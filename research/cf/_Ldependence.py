import numpy as np, io, sys, itertools, time
from math import comb
from scipy.sparse.linalg import LinearOperator, eigsh
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_Ldependence.out","w",encoding="utf-8")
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
# cache structure per model
cache={}
def prep(d_s,L):
    if (d_s,L) in cache: return cache[(d_s,L)]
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
    reps=[c[0] for c in cosets]
    cache[(d_s,L)]=(M,MS,spanlist,cosets,reps,popc,len(plaq),ns,NL,N,sites,idx,lid,plaq)
    return cache[(d_s,L)]
def run(d_s,L,beta):
    M,MS,spanlist,cosets,reps,popc,nP,ns,NL,N,sites,idx,lid,plaq=prep(d_s,L)
    ii=np.arange(N,dtype=np.int64)
    qsum=np.zeros(N)
    for pl in plaq:
        t=np.zeros(N,dtype=np.int64)
        for l in pl: t^=((ii>>l)&1)
        qsum+=1.0-2.0*t.astype(np.float64); del t
    del ii
    Mf=np.exp(-beta/2*(nP-qsum)); del qsum    # CORRECT convention
    mh=wht(Mf)/N; del Mf
    a=np.array([mh[x] for x in spanlist]); del mh
    tau=np.tanh(beta)
    specs=[]
    for rep in reps:
        f=np.array([tau**popc[rep^x] for x in spanlist])
        def mv(v,a=a,f=f):
            g=wht(wht(a.copy())*wht(v.copy()))/MS
            return wht(wht(a.copy())*wht(f*g))/MS
        op=LinearOperator((MS,MS),matvec=mv,dtype=np.float64)
        ev=np.sort(eigsh(op,k=6,which='LA',ncv=20,tol=1e-12,maxiter=600,return_eigenvectors=False))[::-1]
        specs.append(ev)
    lam0=specs[0][0]
    b0=specs[0]/lam0
    mu=np.sort(np.array([s[0] for s in specs])/lam0)[::-1]
    return b0,mu
P("dimcheck (CLAUDE.md 7.7):  d_s=2 L=2 -> NL=8 plaq=4 N=256 ; d_s=2 L=3 -> NL=18 plaq=9 N=262144 ; d_s=3 L=2 -> NL=24 plaq=24 N=1.68e7")
P("")
P("=== d_s=2 (2+1 dims) : m_phys at L=2 and L=3 ===")
P("%-6s %-14s %-14s %-14s %-14s %-10s"%("beta","mu1 (L=2)","m (L=2)","mu1 (L=3)","m (L=3)","m3/m2"))
res={}
for beta in (0.5,0.7,0.9,1.1):
    b0a,mua=run(2,2,beta)
    b0b,mub=run(2,3,beta)
    ma=-np.log(max(b0a[1],mua[1])); mb=-np.log(max(b0b[1],mub[1]))
    res[beta]=(ma,mb)
    P("%-6.2f %-14.10f %-14.10f %-14.10f %-14.10f %-10.6f"%(beta,mua[1],ma,mub[1],mb,mb/ma))
    P("       L=2: block0_2=%.10f  mu1=%.10f  -> gap from %s"%(b0a[1],mua[1],"sector" if mua[1]>=b0a[1] else "block0"))
    P("       L=3: block0_2=%.10f  mu1=%.10f  -> gap from %s"%(b0b[1],mub[1],"sector" if mub[1]>=b0b[1] else "block0"))
P("")
P("=== d_s=3 (3+1 dims) : m_phys at L=2 (correct convention, cf CF173) ===")
P("%-6s %-14s %-14s %-16s"%("beta","mu1","m_phys","m*e^{8 beta}"))
for beta in (0.4,0.55,0.7,0.85,1.0,1.2,1.5,2.0):
    b0,mu=run(3,2,beta)
    m=-np.log(max(b0[1],mu[1]))
    P("%-6.2f %-14.10f %-14.10f %-16.6f"%(beta,mu[1],m,m*np.exp(8*beta)))
P("")
P("=== L-dependence of m_phys (d_s=2) ===")
for beta in (0.5,0.7,0.9,1.1):
    ma,mb=res[beta]
    P("  beta=%.1f : m(L=2)=%.6f  m(L=3)=%.6f  ratio=%.4f"%(beta,ma,mb,mb/ma))
OUT.close()
