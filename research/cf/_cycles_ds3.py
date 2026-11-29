import numpy as np, io, sys, itertools
from math import comb
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_cycles_ds3.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): d_s=3, L=2 -> NL=24 ; plaq=C(3,2)*8=24 ; tp=24")
d_s=3; L=2; ns=L**d_s; NL=d_s*ns
assert NL==24 and comb(3,2)*ns==24 and len([])==0
sites=list(itertools.product(range(L),repeat=d_s))
idx={s:i for i,s in enumerate(sites)}
def sidv(xs): return idx[tuple(x%L for x in xs)]
def lid(xs,a): return a*ns+idx[tuple(x%L for x in xs)]
tp=[]
for xs in sites:
    for a in range(d_s):
        y=list(xs); y[a]=(xs[a]+1)%L
        tp.append((sidv(xs),sidv(y),lid(xs,a)))
P("  NL=%d ns=%d tp=%d"%(NL,ns,len(tp)))
# d-matrix
D=np.zeros((1<<ns,NL))
for u0 in range(1<<ns):
    u0d=[(u0>>s)&1 for s in range(ns)]
    for (s1,s2,ll) in tp: D[u0,ll]+= 1.0 if u0d[s1]==u0d[s2] else -1.0
beta=0.7
COSH=np.cosh(beta*D); SINH=np.sinh(beta*D)
sc=abs(float(np.prod(COSH,axis=1).sum()))
def isnz(mask):
    tot=np.ones(1<<ns)
    for l in range(NL): tot=tot*(SINH[:,l] if ((mask>>l)&1) else COSH[:,l])
    return abs(float(tot.sum()))>1e-9*sc
# boundary operator matrix
A=np.zeros((ns,NL),dtype=np.int64)
for v,xs in enumerate(sites):
    for a in range(d_s):
        A[v,lid(xs,a)]^=1
        z=list(xs); z[a]=(xs[a]-1)%L
        A[v,lid(z,a)]^=1
# GF(2) row reduce -> kernel basis
M=A.copy()%2
piv=[]; r=0
for c in range(NL):
    p=None
    for i in range(r,ns):
        if M[i,c]==1: p=i; break
    if p is None: continue
    M[[r,p]]=M[[p,r]]
    for i in range(ns):
        if i!=r and M[i,c]==1: M[i]=(M[i]+M[r])%2
    piv.append(c); r+=1
free=[c for c in range(NL) if c not in piv]
P("  rank(partial)=%d  dim ker=%d  free cols=%s"%(r,len(free),free))
basis=[]
for fc in free:
    v=np.zeros(NL,dtype=np.int64); v[fc]=1
    for i,pc in enumerate(piv):
        if M[i,fc]==1: v[pc]^=1
    basis.append(v)
P("  basis size=%d ; each basis vector weight=%s"%(len(basis),[int(b.sum()) for b in basis]))
rng=np.random.default_rng(11)
P("")
P("=== TEST 1: random CYCLES (must all be nonzero) ===")
nc=300; bad=0
for _ in range(nc):
    coef=rng.integers(0,2,size=len(basis))
    v=np.zeros(NL,dtype=np.int64)
    for i,c in enumerate(coef):
        if c: v^=basis[i]
    mask=int(sum(int(v[l])<<l for l in range(NL)))
    if not isnz(mask): bad+=1
P("  %d random cycles : %d had lambda_S = 0  (prediction 0)"%(nc,bad))
P("")
P("=== TEST 2: random NON-cycles (must all be zero) ===")
def rank_of(vecs):
    m=np.array(vecs,dtype=np.int64)%2
    rr=0
    for c in range(m.shape[1]):
        p=None
        for i in range(rr,m.shape[0]):
            if m[i,c]==1: p=i; break
        if p is None: continue
        m[[rr,p]]=m[[p,rr]]
        for i in range(m.shape[0]):
            if i!=rr and m[i,c]==1: m[i]=(m[i]+m[rr])%2
        rr+=1
    return rr
bad2=0; tested=0
for _ in range(400):
    v=rng.integers(0,2,size=NL)
    # is it a cycle? check A v = 0 mod 2
    if np.all((A@v)%2==0): continue
    tested+=1
    mask=int(sum(int(v[l])<<l for l in range(NL)))
    if isnz(mask): bad2+=1
P("  %d random NON-cycles : %d had lambda_S != 0  (prediction 0)"%(tested,bad2))
P("")
P("=== TEST 3: exhaustive over a spanning set? count nonzero among first 2000 cycles ===")
P("  (skipped; TEST 1/2 already decide the two directions)")
P("")
P("=== reading ===")
P("  if TEST1 bad=0 and TEST2 bad2=0, the characterization lambda_S!=0 <=> cycle is confirmed")
P("  at d_s=3, and rank K = 2^{dim ker partial} = 2^%d = %d"%(len(free),2**len(free)))
OUT.close()
