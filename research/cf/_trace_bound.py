import numpy as np, io, sys, itertools
from math import comb
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_trace_bound.out","w",encoding="utf-8")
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
P("dimcheck (CLAUDE.md 7.7): d_s=2 L=2 -> NL=8 plaq=4 tp=8 ; L=3 -> NL=18 plaq=9 tp=18")
P("")
P("=== TWO certified upper bounds on mu_1 :  ||K P_C|| = max_{S in C} hatF(S)   and   tr(T_C) ===")
P("    tr(T_C) = (sum_{X in span} hatm(X)^2) * (sum_{U in C} hatF(U))    [exact, factorised]")
P("    m_phys >= ln( R(Mf) / min( max_K , tr(T_C) ) )")
P("")
for (d_s,L) in ((2,2),(2,3)):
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
    P("--- d_s=%d L=%d : NL=%d plaq=%d N=%d #cosets=%d ---"%(d_s,L,NL,len(plaq),N,len(cosets)))
    for beta in (0.5,0.7,0.9):
        ii=np.arange(N,dtype=np.int64)
        qs=np.zeros(N)
        for pl in plaq:
            t=np.zeros(N,dtype=np.int64)
            for l in pl: t^=((ii>>l)&1)
            qs+=1.0-2.0*t.astype(np.float64); del t
        Mf=np.exp(-beta/2*(len(plaq)-qs)); del qs
        # F
        F=np.zeros(N)
        for u0 in range(1<<ns):
            u0d=[(u0>>s)&1 for s in range(ns)]
            dd=np.zeros(NL)
            for (s1,s2,ll) in tp:
                dd[ll]+= 1.0 if u0d[s1]==u0d[s2] else -1.0
            arr=np.ones(1)
            for ll in range(NL):
                nn=arr.size; a1=np.exp(beta*dd[ll]); b1=np.exp(-beta*dd[ll])
                new=np.empty(2*nn); new[:nn]=arr*a1; new[nn:]=arr*b1; arr=new
            F+=arr
        Fh=wht(F); del F
        mh=wht(Mf.copy())/N
        m2=float(np.sum(mh[spanlist]**2))
        g=Mf*Mf
        gh=wht(g.copy())
        R=float(np.dot(Fh,gh*gh))/N/float(np.dot(Mf,Mf))
        maxK=max(float(np.max(Fh[list(c)])) for c in cosets[1:])
        # trace bound: use the largest-trace nonzero coset
        tr=max(float(np.sum(Fh[list(c)]))*m2 for c in cosets[1:])
        best=min(maxK,tr)
        P("    beta=%.2f  max_K=%.6e  tr_max=%.6e  -> best=%.6e   m>=%.8f  (old %.8f)"%(
            beta,maxK,tr,best,np.log(R/best) if R>best else float('nan'),
            np.log(R/maxK) if R>maxK else float('nan')))
        del Mf,mh,g,gh,Fh
    P("")
P("reference exact m_phys (CF175): L=2: 1.0202186359 / 0.3597146299 / 0.1306339292")
P("                               L=3: 1.6614656163 / 0.3215072982 / 0.0439696673")
OUT.close()
