import numpy as np, io, sys, itertools
from math import comb
from scipy.sparse.linalg import LinearOperator, eigsh
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_variational_bound.out","w",encoding="utf-8")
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
def prep(d_s,L):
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
    def ms(pl):
        m=0
        for l in pl: m^=(1<<l)
        return m
    SP=[ms(pl) for pl in plaq]
    sb=reduce_basis(SP); M=len(sb); MS=1<<M
    spanlist=[0]*MS
    for j in range(1,MS):
        lb=j&-j; spanlist[j]=spanlist[j^lb]^sb[lb.bit_length()-1]
    A_=np.zeros((ns,NL),dtype=np.int64)
    for v,xs in enumerate(sites):
        for d in range(d_s):
            A_[v,lid(xs,d)]^=1
            z=list(xs); z[d]=(xs[d]-1)%L
            A_[v,lid(z,d)]^=1
    Mw=A_.copy()%2; piv=[]; r=0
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
    return dict(ns=ns,NL=NL,N=N,sites=sites,idx=idx,lid=lid,plaq=plaq,M=M,MS=MS,
                spanlist=spanlist,kern=kern,cosets=cosets,popc=popc)
def analyse(d_s,L,beta):
    d=prep(d_s,L)
    N=d['N']; nP=len(d['plaq']); spanlist=d['spanlist']; MS=d['MS']
    ii=np.arange(N,dtype=np.int64)
    qsum=np.zeros(N)
    for pl in d['plaq']:
        t=np.zeros(N,dtype=np.int64)
        for l in pl: t^=((ii>>l)&1)
        qsum+=1.0-2.0*t.astype(np.float64); del t
    del ii
    Mf=np.exp(-beta/2*(nP-qsum)); del qsum
    mh=wht(Mf)/N; del Mf
    a=np.array([mh[x] for x in spanlist]); del mh
    tau=np.tanh(beta)
    popc=d['popc']
    out=[]
    for rep in [c[0] for c in d['cosets']]:
        f=np.array([tau**popc[rep^x] for x in spanlist])
        def mv(v,a=a,f=f):
            g=wht(wht(a.copy())*wht(v.copy()))/MS
            return wht(wht(a.copy())*wht(f*g))/MS
        op=LinearOperator((MS,MS),matvec=mv,dtype=np.float64)
        ev=eigsh(op,k=2,which='LA',ncv=12,tol=1e-12,maxiter=600,return_eigenvectors=False)
        ev=np.sort(ev)[::-1]
        # trial 1: w=e_0  -> R = Weff[0,0] = sum_U a(U)^2 f(U)
        R_e0=float(np.dot(a*a,f))
        # trial 2: w=a   -> R = <a,Weff a>/<a,a>
        Wa=mv(a.copy())
        R_a=float(np.dot(a,Wa)/np.dot(a,a))
        out.append((ev[0],R_e0,R_a))
    out.sort(key=lambda z:-z[0])
    lam0=out[0][0]; mu1=out[1][0]
    return dict(lam0=lam0,mu1=mu1,
                R_e0_0=out[0][1],R_e0_1=out[1][1],
                R_a_0=out[0][2],R_a_1=out[1][2],nsect=len(out))
P("dimcheck (CLAUDE.md 7.7): d_s=2 L=2/L=3 ; d_s=3 L=2")
P("")
P("=== variational LOWER bound for m_phys :  m >= -ln(R_1/R_0) ===")
P("%-12s %-6s %-14s %-16s %-16s %-14s"%("model","beta","m_exact","m_var(e_0)","m_var(a)","tightness"))
for (d_s,L) in ((2,2),(2,3),(3,2)):
    for beta in (0.5,0.7,0.9,1.1):
        r=analyse(d_s,L,beta)
        m=-np.log(r['mu1']/r['lam0'])
        mv0=-np.log(r['R_e0_1']/r['R_e0_0'])
        mva=-np.log(r['R_a_1']/r['R_a_0'])
        P("%-12s %-6.2f %-14.10f %-16.10f %-16.10f %-14.4f"%(
            "d_s=%d,L=%d"%(d_s,L),beta,m,mv0,mva,(mv0/m if m>0 else float('nan'))))
P("")
P("=== reading ===")
P("  m_var <= m_exact always (it is a lower bound).")
P("  tightness = m_var/m_exact : how much the closed-form trial loses.")
OUT.close()
