import numpy as np, io, sys, itertools, time
from math import comb
from scipy.sparse.linalg import LinearOperator, eigsh
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_flux_area_law.out","w",encoding="utf-8")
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
def block_tops(d_s,L,beta):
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
    Q=np.zeros(N)
    for pl in plaq:
        t=np.zeros(N,dtype=np.int64)
        for l in pl: t^=((ii>>l)&1)
        Q+=t.astype(np.float64); del t
    Q/=len(plaq); del ii
    mh=wht(np.exp(-beta*len(plaq)*(1.0-Q)))/N; del Q
    a=np.array([mh[x] for x in spanlist]); del mh
    tau=np.tanh(beta)
    # ker d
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
    tops=[]
    for c in cosets:
        rep=c[0]
        f=np.array([tau**popc[rep^x] for x in spanlist])
        def mv(v,a=a,f=f):
            g=wht(wht(a.copy())*wht(v.copy()))/MS
            return wht(wht(a.copy())*wht(f*g))/MS
        op=LinearOperator((MS,MS),matvec=mv,dtype=np.float64)
        ev=eigsh(op,k=1,which='LA',ncv=6,tol=1e-10,maxiter=400,return_eigenvectors=False)
        tops.append(float(ev[0]))
    tops=np.sort(np.array(tops))[::-1]
    return tops,tops/tops[0],M,len(cosets),NL,len(plaq)
P("=== flux-sector counts and the exponent law ===")
P("dimcheck per model printed below (CLAUDE.md 7.7)")
P("")
betas=(0.5,0.7,1.0)
summary={}
for (d_s,L) in ((2,2),(2,3),(3,2)):
    P("--- d_s=%d L=%d : spacetime %d+1 dims ---"%(d_s,L,d_s))
    ns,NL,N,_,_,_,_,_=setup(d_s,L)
    P("    NL_space=%d plaq=C(%d,2)*%d=%d tp=%d N=%d"%(
        NL,d_s,L**d_s,comb(d_s,2)*L**d_s,NL,N))
    for beta in betas:
        t0=time.time()
        tops,r,M,nsec,_,_=block_tops(d_s,L,beta)
        m=-np.log(r[1])
        summary[(d_s,L,beta)]=(M,nsec,r,m)
        P("    beta=%.2f  dim span=%d  #sectors=%d  tops/lam0 = %s"%(beta,M,nsec,
            " ".join("%.8f"%x for x in r)))
        P("             m_phys=-ln(mu1)=%.10f   m*e^{4b}=%.6f  m*e^{6b}=%.6f  m*e^{8b}=%.6f  [%.0fs]"%(
            m,m*np.exp(4*beta),m*np.exp(6*beta),m*np.exp(8*beta),time.time()-t0))
    P("")
P("=== decisive test: exponent vs 2^{d_s} vs 2*L^{d_s-1} ===")
P("%-12s %-8s %-16s %-16s %-16s"%("model","beta","m*e^{2^d_s b}","m*e^{2L^{d_s-1} b}","m"))
for (d_s,L) in ((2,2),(2,3),(3,2)):
    for beta in betas:
        if (d_s,L,beta) not in summary: continue
        M,nsec,r,m=summary[(d_s,L,beta)]
        e1=np.exp(2**d_s*beta); e2=np.exp(2*L**(d_s-1)*beta)
        P("%-12s %-8.2f %-16.6f %-16.6f %-16.10f"%("d_s=%d,L=%d"%(d_s,L),beta,m*e1,m*e2,m))
P("")
P("=== number of sectors vs 2^{d_s} ===")
for (d_s,L) in ((2,2),(2,3),(3,2)):
    for beta in betas[:1]:
        if (d_s,L,beta) in summary:
            M,nsec,r,m=summary[(d_s,L,beta)]
            P("  d_s=%d L=%d : #sectors=%d  (2^{d_s}=%d)"%(d_s,L,nsec,2**d_s))
OUT.close()
