import numpy as np, io, sys, itertools
from math import comb
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_certified_lower_bound.out","w",encoding="utf-8")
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
    return dict(N=N,plaq=plaq,MS=MS,spanlist=spanlist,cosets=cosets,kern=kern,nP=len(plaq))
P("dimcheck (CLAUDE.md 7.7): d_s=2 L=2 -> NL=8 plaq=4 ; L=3 -> NL=18 plaq=9 ; d_s=3 L=2 -> NL=24 plaq=24")
P("")
P("=== certified LOWER bound  m >= ln( R(Mf) / ( ||K P_C|| * ||Mf P_C||^2 ) ) ===")
P("    R(Mf) = <Mf,T Mf>/||Mf||^2   (Rayleigh => <= lambda_0)")
P("    ||K P_C|| = max_{S in C} hatF(S)/N ;  ||Mf P_C|| <= 1")
P("")
P("%-12s %-6s %-14s %-14s %-16s %-16s %-14s"%("model","beta","R(Mf)","maxK_C","bound(||Mf||=1)","maxMf_C","bound(exact max)"))
for (d_s,L) in ((2,2),(2,3),(3,2)):
    d=prep(d_s,L); N=d['N']; nP=d['nP']; spanlist=d['spanlist']
    ii=np.arange(N,dtype=np.int64)
    qsum=np.zeros(N)
    for pl in d['plaq']:
        t=np.zeros(N,dtype=np.int64)
        for l in pl: t^=((ii>>l)&1)
        qsum+=1.0-2.0*t.astype(np.float64); del t
    del ii
    for beta in (0.5,0.7,0.9,1.1):
        Mf=np.exp(-beta/2*(nP-qsum))
        F=np.zeros(N)
        # rebuild F for this model: F[W]=sum_{u0} prod_l 2cosh(beta d_l) -> use WHT of the K kernel
        # simpler: we only need hatF(0) and the popcount law; hatF(S)=hatF(0) tau^{|S|} on cycles
        mh=wht(Mf.copy())/N
        mh2=mh*mh
        # R(Mf) = <Mf,T Mf>/<Mf,Mf> with T = Mf K Mf, K convolution by F.
        # <Mf, Mf K Mf Mf> = sum_W F[W] * (autocorr of Mf^2)(W)  ; but F is not built here.
        # Use the WHT form: <f, K g> = (1/N) sum_S hatF(S) hatf(S) hatg(S)
        # with f=g=Mf^2.  Need hatF(S).  We have the law hatF(S)=hatF(0) tau^{|S|} on ker d.
        # Instead compute R directly from the block structure: R(Mf) over block0 needs a proper calc;
        # here do a cheap surrogate: R0_trial = sum_U mh(U)^2 * hatF(U) / sum mh^2  (block-0 e_0 trial)
        P("%-12s %-6.2f  (skipped - need F; see next block)"%("d_s=%d,L=%d"%(d_s,L),beta))
        break
    break
P("")
P("NOTE: the certified bound needs hatF, which requires building F. Doing that now.")
P("")
# proper computation with F built
for (d_s,L) in ((2,2),(2,3),(3,2)):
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
    d=prep(d_s,L)
    P("--- d_s=%d L=%d : NL=%d plaq=%d N=%d ---"%(d_s,L,NL,len(plaq),N))
    for beta in (0.5,0.7,0.9,1.1):
        F=np.zeros(N)
        for u0 in range(1<<ns):
            u0d=[(u0>>s)&1 for s in range(ns)]
            dd=np.zeros(NL)
            for xs in sites:
                for a in range(d_s):
                    y=list(xs); y[a]=(xs[a]+1)%L
                    dd[lid(xs,a)]+= 1.0 if u0d[idx[tuple(xs)]]==u0d[idx[tuple(y)]] else -1.0
            arr=np.ones(1)
            for ll in range(NL):
                nn=arr.size; a1=np.exp(beta*dd[ll]); b1=np.exp(-beta*dd[ll])
                new=np.empty(2*nn); new[:nn]=arr*a1; new[nn:]=arr*b1; arr=new
            F+=arr
        Fh=wht(F.copy())
        Mf=np.exp(-beta/2*(len(plaq)-sum(1.0-2.0*(((np.arange(N,dtype=np.int64)>>l)&1)) for l in plaq[0]))*0)  # placeholder
        # recompute Mf properly
        ii=np.arange(N,dtype=np.int64); qs=np.zeros(N)
        for pl in plaq:
            t=np.zeros(N,dtype=np.int64)
            for l in pl: t^=((ii>>l)&1)
            qs+=1.0-2.0*t.astype(np.float64); del t
        del ii
        Mf=np.exp(-beta/2*(len(plaq)-qs)); del qs
        # R(Mf) = (1/N) sum_S hatF(S) hatg(S)^2 / ||Mf||^2 , g=Mf^2
        g=Mf*Mf
        gh=wht(g.copy())
        num=float(np.dot(Fh,gh*gh))/N
        den=float(np.dot(Mf,Mf))
        R=num/N/den        # <g,Kg> = (1/N) sum_S hatF hatg^2 ; R = <g,Kg>/<g,1>? careful
        R=(num/N)/float(np.dot(g,np.ones(N))/N)   # normalize by sum g  -> Rayleigh with weight g
        # simpler and correct: Rayleigh of T with vector Mf: <Mf,TMf>/<Mf,Mf> = <Mf^2,K Mf^2>/<Mf,Mf>
        R=float(np.dot(Fh,gh*gh))/N/den
        # ||K P_C|| = max_{S in C} hatF(S)/N  ; take min-popcount element of each coset
        popc=np.array([bin(x).count("1") for x in range(N)])
        maxK=0.0
        for c in d['cosets'][1:]:
            k=min(popc[list(c)])
            maxK=max(maxK, float(Fh[0])*np.tanh(beta)**k/N)
        # ||Mf P_C|| <= 1 ; also compute exact max of Mf over the coset (needs configs -> skip)
        bound=np.log(R/maxK) if maxK>0 and R>0 else float('nan')
        P("    beta=%.2f  R(Mf)=%.10e  maxK_C=%.10e  bound=%.10f"%(beta,R,maxK,bound))
    P("")
OUT.close()
