import numpy as np, io, sys, itertools, time
from math import comb
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_4d_k3_interval2.out","w",encoding="utf-8")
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
t0=time.time()
d_s=3; L=2; ns=L**d_s; NL=d_s*ns; N=1<<NL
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
P("dimcheck (CLAUDE.md 7.7): d_s=%d L=%d -> NL=%d plaq=%d tp=%d (4D) OK"%(d_s,L,NL,len(plaq),len(tp)))
P("EST PEAK: ~1.0 GB (all arrays length MS=16384)")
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
ker=set()
for cv in itertools.product([0,1],repeat=len(kb)):
    v=0
    for i,c in enumerate(cv):
        if c: v^=kb[i]
    ker.add(v)
seen=set(); cosets=[]
for s in sorted(ker):
    if s in seen: continue
    c=tuple(sorted([s^x for x in spanlist])); cosets.append(c); seen|=set(c)
P("dim span=%d MS=%d |ker d|=%d #sectors=%d [%.0fs]"%(M,MS,len(ker),len(cosets),time.time()-t0))
ig=np.arange(MS)
for beta in (0.7,1.0):
    ii=np.arange(N,dtype=np.int64)
    qs=np.zeros(N)
    for pl in plaq:
        t=np.zeros(N,dtype=np.int64)
        for l in pl: t^=((ii>>l)&1)
        qs+=1.0-2.0*t.astype(np.float64); del t
    Mf=np.exp(-beta/2*(len(plaq)-qs)); del qs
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
    mvec=np.array([mh[v] for v in spanlist]); del mh,Mf
    mhh=wht(mvec.copy()); Amat=wht(mhh*mhh)/MS
    hat_m2=float(np.dot(mvec,mvec))
    P("  beta=%.2f : F/mhat built [%.0fs]"%(beta,time.time()-t0))
    def fvec(rep): return np.array([Fh[rep^v] for v in spanlist])
    def matvec(fC,v):
        g=wht(wht(mvec.copy())*wht(v.copy()))/MS
        return wht(wht(mvec.copy())*wht(fC*g))/MS
    def rayleigh(fC,iters=60):
        v=np.ones(MS)
        for _ in range(iters):
            w=matvec(fC,v); nw=np.linalg.norm(w); v=w/nw
        return float(v@matvec(fC,v))/float(v@v)
    f0=fvec(0); lam0_lb=rayleigh(f0)
    fh0=wht(f0.copy()); B0=wht(fh0*fh0)/MS
    tr2_0=float(np.sum(Amat*Amat*B0))
    lam0_ub=min(hat_m2*float(np.sum(f0)), np.sqrt(max(tr2_0,0.0)))
    # only the sector with the largest top decides mu_1^UB; test all
    best_ub=0.0; best_lb=0.0; rows=[]
    for ci,c in enumerate(cosets):
        if ci==0: continue
        rep=c[0]; fC=fvec(rep)
        trC=hat_m2*float(np.sum(fC))
        fh=wht(fC.copy()); B2=wht(fh*fh)/MS
        tr2=float(np.sum(Amat*Amat*B2))
        maxK=float(np.max(Fh[list(c)]))
        ub2=min(maxK,trC,np.sqrt(max(tr2,0.0)))
        # k=3 (loop over d1, all arrays length MS)
        tr3=0.0
        h=fC.copy()
        for d1 in range(MS):
            hd=fC*fC[d1^ig]
            gh=wht(hd.copy())
            B3row=wht(gh*fh)/MS
            tr3+=Amat[d1]*float(np.dot(Amat*Amat[d1^ig],B3row))
        ub3=min(ub2, tr3**(1/3) if tr3>0 else np.inf)
        lb=rayleigh(fC)
        rows.append((ci,ub2,ub3,lb,tr3))
        best_ub=max(best_ub,ub3); best_lb=max(best_lb,lb)
        P("   sector %d: ub(k<=2)=%.6e  ub(k<=3)=%.6e  lb=%.6e  tr3=%.6e [%.0fs]"%(
            ci,ub2,ub3,lb,tr3,time.time()-t0))
    lo=np.log(lam0_lb/best_ub); hi=np.log(lam0_ub/best_lb)
    P("   lam0 in [%.10e, %.10e]"%(lam0_lb,lam0_ub))
    P("   CERTIFIED 4D:  %.12f  <=  m_phys  <=  %.12f"%(lo,hi))
    P("[%.0fs]"%(time.time()-t0))
OUT.close()
