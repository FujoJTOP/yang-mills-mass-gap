import numpy as np, io, sys, itertools, time
from math import comb
from scipy.sparse.linalg import LinearOperator, eigsh
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_ds3_beta_scan.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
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
P("dimcheck (CLAUDE.md 7.7): d_s=3 L=2 -> NL_space=%d ; plaq=C(3,2)*8=%d ; tp=%d ; 4D links=%d OK"%(NL,len(plaq),len(tp),2*NL))
P("EST PEAK: ~0.9 GB")
def wht(a):
    n=a.size; h=1
    while h<n:
        v=a.reshape(-1,2,h); t=v[:,0,:]-v[:,1,:]; v[:,0,:]+=v[:,1,:]; v[:,1,:]=t; h*=2
    return a
def masksum(pl):
    m=0
    for l in pl: m^=(1<<l)
    return m
SP=[masksum(pl) for pl in plaq]
def reduce_basis(vecs):
    piv={}
    for v in vecs:
        x=v
        for p in sorted(piv,reverse=True):
            if (x>>p)&1: x^=piv[p]
        if x: piv[x.bit_length()-1]=x
    return [piv[k] for k in sorted(piv,reverse=True)]
spanbasis=reduce_basis(SP); M=len(spanbasis); MS=1<<M
spanlist=[0]*MS
for j in range(1,MS):
    lb=j&-j; prev=j^lb; b=spanbasis[lb.bit_length()-1]
    spanlist[j]=spanlist[prev]^b
P("  dim span=%d |span|=%d"%(M,MS))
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
P("  |ker d|=%d #cosets=%d (8 't Hooft sectors)"%(len(kern),len(cosets)))
popc=np.array([bin(x).count("1") for x in range(N)])
P("")
P("%-6s %-34s %-12s %-12s %-12s %-12s %-12s"%("beta","8 sector tops / lambda0 (sorted)","m_phys(n=1)","-ln n2","-ln n3","1-lam1","lam1"))
out=[]
for beta in (0.40,0.55,0.70,0.85,1.00,1.20,1.50,2.00):
    ii=np.arange(N,dtype=np.int64)
    Q=np.zeros(N)
    for pl in plaq:
        t=np.zeros(N,dtype=np.int64)
        for l in pl: t^=((ii>>l)&1)
        Q+=t.astype(np.float64); del t
    Q/=len(plaq); del ii
    mh=wht(np.exp(-beta*len(plaq)*(1.0-Q)))/N; del Q
    a=np.array([mh[x] for x in spanlist])
    tau=np.tanh(beta)
    tops=[]
    for c in cosets:
        rep=c[0]
        f=np.array([tau**int(popc[rep^x]) for x in spanlist])
        def mv(v,a=a,f=f):
            g=wht(wht(a.copy())*wht(v.copy()))/MS
            h=f*g
            return wht(wht(a.copy())*wht(h))/MS
        op=LinearOperator((MS,MS),matvec=mv,dtype=np.float64)
        ev=eigsh(op,k=1,which='LA',ncv=6,tol=1e-10,maxiter=400,return_eigenvectors=False)
        tops.append(float(ev[0]))
    tops=np.array(tops); tops=np.sort(tops)[::-1]
    lam0=tops[0]
    r=tops/lam0
    m1=-np.log(r[1]); m2=-np.log(r[4]); m3=-np.log(r[7])
    out.append((beta,r,m1,m2,m3))
    P("%-6.2f %-34s %-12.8f %-12.8f %-12.8f %-12.6f %-12.8f"%(
        beta," ".join("%.8f"%x for x in r),m1,m2,m3,1-r[1],r[1]))
    del mh,a
P("")
P("=== m_phys(beta) = -ln(mu_1/mu_0) in 4D (d_s=3, L=2) ===")
for (b,r,m1,m2,m3) in out:
    P("  beta=%.2f  m_phys=%.10f   mu_1=%.10f  mu_2=%.10f  mu_3=%.10f"%(b,m1,r[1],r[4],r[7]))
P("")
P("=== sector ratios: is mu_k = mu_1^k ? ===")
for (b,r,m1,m2,m3) in out:
    P("  beta=%.2f  mu1^2=%.10f vs mu2=%.10f (d=%.2e) ; mu1^3=%.10f vs mu3=%.10f (d=%.2e)"%(
        b,r[1]**2,r[4],abs(r[1]**2-r[4]),r[1]**3,r[7],abs(r[1]**3-r[7])))
P("")
P("=== multiplicities check: tops equal within blocks of |n| ? ===")
for (b,r,m1,m2,m3) in out:
    P("  beta=%.2f  r = %s"%(b," ".join("%.10f"%x for x in r)))
P("")
P("wall %.0fs"%(time.time()-t0))
OUT.close()
