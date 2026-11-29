import numpy as np, io, sys, itertools, time
from math import comb
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_rank_ds3.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): d_s=3, L=2 -> NL=d_s*L^d_s=24 ; plaq=C(3,2)*L^3=24 ; tp=24")
d_s=3; L=2; ns=L**d_s; NL=d_s*ns
assert NL==24 and comb(3,2)*ns==24 and NL==d_s*L**d_s
def sid(x,y,z): return (x*L+y)*L+z
def lid(x,y,z,a): return a*ns+sid(x%L,y%L,z%L)
tp=[]
for x in range(L):
    for y in range(L):
        for z in range(L):
            for d,dd in enumerate(zip((1,0,0),(0,1,0),(0,0,1))):
                tp.append((sid(x,y,z),sid((x+dd[0])%L,(y+dd[1])%L,(z+dd[2])%L),lid(x,y,z,d)))
plaq=[]
for x in range(L):
    for y in range(L):
        for z in range(L):
            for (a,b) in ((0,1),(0,2),(1,2)):
                e1=[0,0,0]; e2=[0,0,0]; e1[a]=1; e2[b]=1
                plaq.append([lid(x,y,z,a),lid(x+e1[0],y+e1[1],z+e1[2],b),
                             lid(x,y,z,b),lid(x+e2[0],y+e2[1],z+e2[2],a)])
P("  NL=%d  tp=%d  plaq=%d"%(NL,len(tp),len(plaq)))
# d vectors for all u0 (2^8 = 256)
D=np.zeros((1<<ns,NL))
for u0 in range(1<<ns):
    u0d=[(u0>>s)&1 for s in range(ns)]
    d=D[u0]
    for (s1,s2,ll) in tp: d[ll]+= 1.0 if u0d[s1]==u0d[s2] else -1.0
beta=0.7
COSH=np.cosh(beta*D); SINH=np.sinh(beta*D)
def lam(Sset):
    ind=np.ones(NL,dtype=bool); ind[list(Sset)]=False
    tot=0.0
    pr=np.ones(1<<ns)
    for l in range(NL):
        pr= pr*(SINH[:,l] if not ind[l] else COSH[:,l])
    # careful: ind[l] True means l notin S -> cosh
    return float(pr.sum())
def lam2(Sset):
    tot=np.ones(1<<ns)
    Ss=set(Sset)
    for l in range(NL):
        tot = tot*(SINH[:,l] if l in Ss else COSH[:,l])
    return float(tot.sum())
scale=float(np.abs(np.ones(1<<ns)*np.prod(COSH,axis=1)).sum())
def isnonzero(Sset):
    v=abs(lam2(Sset))
    return v>1e-9*scale, v
P("")
P("scale (|S|=0 value) = %.6e"%scale)
P("")
P("=== curated candidates ===")
tests=[]
tests.append(("empty",set()))
tests.append(("all 24 links",set(range(NL))))
# straight lines in each direction (the 2x2 torus: a line of length 2)
def line(d,fix):
    S=set()
    for t in range(L):
        c=[0,0,0]; c[d]=t; c[(d+1)%3]=fix[0]; c[(d+2)%3]=fix[1]
        S.add(lid(c[0],c[1],c[2],d))
    return S
for d in range(3):
    for fix in itertools.product(range(L),repeat=2):
        tests.append(("line d=%d fix=%s"%(d,fix),line(d,fix)))
# plaquette edge sets
for i,pl in enumerate(plaq[:6]):
    tests.append(("plaquette %d"%i,set(pl)))
# a couple of random 8-subsets
rng=np.random.default_rng(7)
for k in range(3):
    tests.append(("random %d"%k,set(rng.choice(NL,size=8,replace=False).tolist())))
P("%-30s %-14s %-14s"%("candidate","|lambda|","nonzero?"))
for name,S in tests:
    nz,v=isnonzero(S)
    P("%-30s %-14.6e %-14s"%(name,v,"YES" if nz else "no"))
P("")
P("=== random sample: fraction nonzero ===")
cnt=0; totn=3000
for _ in range(totn):
    S=set(rng.choice(NL,size=int(rng.integers(0,NL+1)),replace=False).tolist())
    if isnonzero(S)[0]: cnt+=1
P("  random subsets: %d / %d nonzero (%.4f)"%(cnt,totn,cnt/totn))
P("")
P("=== random EVEN-|S| only ===")
cnt=0; totn=3000
while totn>0:
    S=set(rng.choice(NL,size=2*int(rng.integers(0,NL//2+1)),replace=False).tolist())
    totn-=1
    if isnonzero(S)[0]: cnt+=1
P("  random even subsets: %d / 3000 nonzero (%.4f)"%(cnt,cnt/3000))
OUT.close()
