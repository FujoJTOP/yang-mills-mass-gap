import numpy as np, io, sys, itertools, time
from math import comb
from scipy.sparse.linalg import LinearOperator, eigsh
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_gap_vs_flux.out","w",encoding="utf-8")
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
def model(d_s,L):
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
def analyse(d_s,L,beta,kmax=6):
    ns,NL,N,sites,idx,lid,tp,plaq=model(d_s,L)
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
    specs=[]
    for c in cosets:
        rep=c[0]
        f=np.array([tau**popc[rep^x] for x in spanlist])
        def mv(v,a=a,f=f):
            g=wht(wht(a.copy())*wht(v.copy()))/MS
            return wht(wht(a.copy())*wht(f*g))/MS
        op=LinearOperator((MS,MS),matvec=mv,dtype=np.float64)
        ev=np.sort(eigsh(op,k=kmax,which='LA',ncv=3*kmax+4,tol=1e-11,maxiter=600,return_eigenvectors=False))[::-1]
        specs.append(ev)
    lam0=specs[0][0]
    b0=specs[0]/lam0
    mu=np.array([s[0] for s in specs])/lam0
    mu=np.sort(mu)[::-1]
    m_gap=-np.log(max(b0[1],mu[1]))
    m_flux=-np.log(mu[1])
    return M,len(cosets),b0,mu,m_gap,m_flux
P("=== GAP vs FLUX ENERGY (corrected) ===")
P("dimcheck: each line prints NL_space, plaq, tp (CLAUDE.md 7.7)")
P("")
P("%-12s %-6s %-6s %-6s %-30s %-30s"%("model","span","#sec","","block0 top-4","sector tops"))
rows={}
for (d_s,L) in ((2,2),(2,3),(3,2)):
    ns,NL,N,_,_,_,_,plaq_=model(d_s,L)
    P("--- d_s=%d L=%d : NL=%d plaq=%d tp=%d N=%d ---"%(d_s,L,NL,len(plaq_),NL,N))
    for beta in (0.5,0.7,0.9,1.1):
        M,nsec,b0,mu,mg,mf=analyse(d_s,L,beta)
        rows[(d_s,L,beta)]=(M,nsec,b0,mu,mg,mf)
        P("   beta=%.2f  span=%d #sectors=%d"%(beta,M,nsec))
        P("        block0 top4/lam0 : %s"%(" ".join("%.10f"%x for x in b0[:4])))
        P("        sector tops/lam0 : %s"%(" ".join("%.10f"%x for x in mu)))
        P("        m_GAP=%.10f (from %s) ; m_FLUX=-ln mu1=%.10f"%(
            mg,"block0-2nd" if b0[1]>=mu[1] else "sector-1",mf))
    P("")
P("=== which dominates the gap ? ===")
for (d_s,L) in ((2,2),(2,3),(3,2)):
    for beta in (0.5,0.7,0.9,1.1):
        M,nsec,b0,mu,mg,mf=rows[(d_s,L,beta)]
        which="block0-2nd" if b0[1]>=mu[1] else "sector-1"
        P("  d_s=%d L=%d beta=%.2f : gap from %-11s (b0_2=%.8f vs mu1=%.8f) m_gap=%.10f"%(
            d_s,L,beta,which,b0[1],mu[1],mg))
P("")
P("=== exponent of m_GAP (local slope d ln m / d beta) ===")
for (d_s,L) in ((2,2),(2,3),(3,2)):
    bs=[0.5,0.7,0.9,1.1]
    for i in range(len(bs)-1):
        b1,b2=bs[i],bs[i+1]
        m1=rows[(d_s,L,b1)][4]; m2=rows[(d_s,L,b2)][4]
        P("  d_s=%d L=%d : beta %.1f->%.1f slope=%.4f"%(d_s,L,b1,b2,(np.log(m2)-np.log(m1))/(b2-b1)))
P("")
P("=== exponent of m_FLUX ===")
for (d_s,L) in ((2,2),(2,3),(3,2)):
    bs=[0.5,0.7,0.9,1.1]
    for i in range(len(bs)-1):
        b1,b2=bs[i],bs[i+1]
        f1=rows[(d_s,L,b1)][5]; f2=rows[(d_s,L,b2)][5]
        P("  d_s=%d L=%d : beta %.1f->%.1f slope=%.4f"%(d_s,L,b1,b2,(np.log(f2)-np.log(f1))/(b2-b1)))
OUT.close()
