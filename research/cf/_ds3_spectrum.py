import numpy as np, io, sys, itertools, time
from math import comb
from scipy.sparse.linalg import LinearOperator, eigsh
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_ds3_spectrum.out","w",encoding="utf-8")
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
P("dimcheck (CLAUDE.md 7.7): d_s=%d L=%d -> NL_space=%d ; plaq=C(%d,2)*%d=%d ; tp=%d ; full 4D links=%d+%d=%d OK"%(
    d_s,L,NL,d_s,L**d_s,len(plaq),len(tp),NL,d_s*L**d_s,NL+d_s*L**d_s))
P("EST PEAK: ~0.9 GB (Q, Mf over 2^%d ; blocks 2^14)"%NL)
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
# reduced basis of span
def reduce_basis(vecs):
    piv={}
    for v in vecs:
        x=v
        for p in sorted(piv,reverse=True):
            if (x>>p)&1: x^=piv[p]
        if x: piv[x.bit_length()-1]=x
    return [piv[k] for k in sorted(piv,reverse=True)]
spanbasis=reduce_basis(SP)
M=len(spanbasis); MS=1<<M
P("  dim span=%d ; |span|=%d"%(M,MS))
spanlist=[0]*MS
for j in range(1,MS):
    lb=j&-j; prev=j^lb; b=spanbasis[lb.bit_length()-1]
    spanlist[j]=spanlist[prev]^b
P("  span enumerated as XOR-group indices [%.0fs]"%(time.time()-t0))
# build Mf and its WHT
beta=float(sys.argv[1]) if len(sys.argv)>1 else 0.7
P("  beta=%.3f"%beta)
ii=np.arange(N,dtype=np.int64)
Q=np.zeros(N)
for pl in plaq:
    t=np.zeros(N,dtype=np.int64)
    for l in pl: t^=((ii>>l)&1)
    Q+=t.astype(np.float64); del t
Q/=len(plaq)                       # Q = fraction of satisfied plaquettes
del ii
Mf=np.exp(-beta*len(plaq)*(1.0-Q)); del Q
mh=wht(Mf)/N; del Mf
P("  mhat built [%.0fs]"%(time.time()-t0))
a=np.array([mh[x] for x in spanlist])
P("  a = mhat|span : min=%.6e max=%.6e"%(a.min(),a.max()))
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
P("  |ker d|=%d ; #cosets=%d ; reps=%s [%.0fs]"%(len(kern),len(cosets),[bin(c[0]) for c in cosets],time.time()-t0))
# spectral computation per block
popc=np.array([bin(x).count("1") for x in range(N)])
P("")
P("=== block Perron roots (beta=%.3f) ==="%beta)
P("%-4s %-22s %-14s %-40s"%("blk","rep","Perron/lambda0","top-4 of block / Perron"))
res=[]
for ci,c in enumerate(cosets):
    rep=c[0]
    f=np.array([tau**int(popc[rep^x]) for x in spanlist])
    def mv(v):
        g=wht(wht(a.copy())*wht(v.copy()))/MS
        h=f*g
        return wht(wht(a.copy())*wht(h))/MS
    op=LinearOperator((MS,MS),matvec=mv,dtype=np.float64)
    ev=eigsh(op,k=4,which='LA',ncv=12,tol=1e-10,maxiter=500,return_eigenvectors=False)
    ev=np.sort(ev)[::-1]
    res.append((ci,rep,ev))
    P("%-4d %-22s %-14.10f %-40s"%(ci,bin(rep),ev[0]," ".join("%.8f"%(x/ev[0]) for x in ev)))
P("")
tops=np.array([r[2][0] for r in res])
lam0=tops.max()
P("=== global lambda_0 = %.10e (block %d) ==="%(lam0,int(np.argmax(tops))))
P("block tops / lambda_0 : %s"%(" ".join("%.10f"%(x/lam0) for x in tops)))
# global top-4 (union)
alltop=sorted([tuple(r[2]) for r in res],key=lambda z:-z[0])
P("")
P("global top-8 / lambda_0 :")
flat=np.sort(np.concatenate([r[2] for r in res]))[::-1]
P("  %s"%(" ".join("%.10f"%(x/lam0) for x in flat[:8])))
deg=sum(1 for x in flat if x/lam0>1-1e-9)
P("  top degeneracy = %d ; first non-degenerate ratio = %.10f"%(deg,flat[deg]/lam0))
P("")
P("m_phys = -ln(lambda_%d/lambda_0) = %.10f"%(deg,-np.log(flat[deg]/lam0)))
P("")
P("wall time %.0fs"%(time.time()-t0))
OUT.close()
