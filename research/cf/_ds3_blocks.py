import numpy as np, io, sys, itertools, time
from math import comb
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_ds3_blocks.out","w",encoding="utf-8")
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
# DIMENSION GATE (CLAUDE.md 7.7)
assert NL==d_s*L**d_s, "NL mismatch"
assert len(plaq)==comb(d_s,2)*L**d_s, "plaq mismatch"
assert len(tp)==NL, "tp mismatch"
P("dimcheck (CLAUDE.md 7.7): d_s=%d L=%d -> NL_space=%d ; plaq=C(%d,2)*%d=%d ; tp=%d ; d*L^d=%d (4D spacetime) OK"%(
    d_s,L,NL,d_s,L**d_s,len(plaq),len(tp),d_s*L**d_s))
P("EST PEAK: ~1.1 GB (Q, Mf, idx over 2^%d) ; block 2^14 each"%NL)
P("")
P("dim span, dim ker d ...")
def masksum(pl):
    m=0
    for l in pl: m^=(1<<l)
    return m
SP=[masksum(pl) for pl in plaq]
# GF(2) basis of span
spanlist=[0]
for s in SP:
    spanlist = spanlist + [x^s for x in spanlist]
spanlist=sorted(set(spanlist))
P("  |span| = %d  (dim %d)"%(len(spanlist),int(np.log2(len(spanlist)))))
# ker d
A=np.zeros((ns,NL),dtype=np.int64)
for v,xs in enumerate(sites):
    for a in range(d_s):
        A[v,lid(xs,a)]^=1
        z=list(xs); z[a]=(xs[a]-1)%L
        A[v,lid(z,a)]^=1
M=A.copy()%2; piv=[]; r=0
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
kernbasis=[]
for fc in free:
    v=np.zeros(NL,dtype=np.int64); v[fc]=1
    for i,pc in enumerate(piv):
        if M[i,fc]==1: v[pc]^=1
    kernbasis.append(int(sum(int(v[l])<<l for l in range(NL))))
P("  dim ker d = %d ; [ker d : span] = 2^%d = %d"%(len(kernbasis),len(kernbasis)-int(np.log2(len(spanlist))),2**(len(kernbasis)-int(np.log2(len(spanlist))))))
# coset reps of span in ker d : pick reps via quotient
# represent ker d as span + extra basis; quotient by span
kern_dim=len(kernbasis); span_dim=int(np.log2(len(spanlist)))
# enlarge span to ker d
def reduce_basis(vecs):
    red=[]; pivots={}
    for v in vecs:
        x=v
        for p,b in pivots.items():
            if (x>>p)&1: x^=b
        if x==0: continue
        p=x.bit_length()-1; pivots[p]=x; red.append(x)
    return red
sub=reduce_basis(spanlist)
allb=reduce_basis(list(sub)+kernbasis)
P("  dim(span+ker)=%d ; dim span=%d"%(len(allb),len(sub)))
# build quotient: reps
reps=[0]
for b in allb:
    if not any(True for _ in []): pass
# compute ker d set (2^17 = 131072)
kern=set()
for cv in itertools.product([0,1],repeat=kern_dim):
    v=0
    for i,c in enumerate(cv):
        if c: v^=kernbasis[i]
    kern.add(v)
P("  |ker d| = %d  [%.0fs]"%(len(kern),time.time()-t0))
# cosets of span inside ker d
seen=set(); cosets=[]
for s in sorted(kern):
    if s in seen: continue
    c=tuple(sorted([s^x for x in spanlist]))
    cosets.append(c); seen|=set(c)
P("  #cosets inside ker d = %d (each size %d)"%(len(cosets),len(spanlist)))
P("  reps = %s"%[bin(c[0]) for c in cosets])
P("  [%.0fs]"%(time.time()-t0))
OUT.close()
