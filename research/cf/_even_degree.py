import numpy as np, io, sys, itertools
from math import comb
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_even_degree.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
def build(d_s,L):
    ns=L**d_s; NL=d_s*ns
    sites=list(itertools.product(range(L),repeat=d_s))
    idx={s:i for i,s in enumerate(sites)}
    def sidv(xs): return idx[tuple(x%L for x in xs)]
    def lid(xs,a): return a*ns+idx[tuple(x%L for x in xs)]
    tp=[]
    for xs in sites:
        for a in range(d_s):
            y=list(xs); y[a]=(xs[a]+1)%L
            tp.append((sidv(xs),sidv(y),lid(xs,a)))
    return ns,NL,sites,lid,tp
def gf2_rank(A):
    M=A.copy()%2; r=0
    for c in range(M.shape[1]):
        p=None
        for i in range(r,M.shape[0]):
            if M[i,c]==1: p=i; break
        if p is None: continue
        M[[r,p]]=M[[p,r]]
        for i in range(M.shape[0]):
            if i!=r and M[i,c]==1: M[i]=(M[i]+M[r])%2
        r+=1
    return r
P("=== even-degree (cycle) subspace dimension over GF(2) ===")
P("  %-8s %-5s %-5s %-9s %-9s %-12s"%("model","NL","ns","rank(A)","dim ker","2^dim"))
res={}
for (d_s,L) in ((1,2),(1,3),(1,4),(2,2),(2,3),(3,2)):
    ns,NL,sites,lid,tp=build(d_s,L)
    rows=[]
    for xs in sites:
        cfg=np.zeros(NL,dtype=np.int64)
        for a in range(d_s):
            cfg[lid(xs,a)]^=1
            z=list(xs); z[a]=(xs[a]-1)%L
            cfg[lid(z,a)]^=1
        rows.append(cfg)
    A=np.array(rows,dtype=np.int64)%2
    r=gf2_rank(A); dim=NL-r
    res[(d_s,L)]=(NL,ns,r,dim)
    P("  d%dL%-4d %-5d %-5d %-9d %-9d %-12d"%(d_s,L,NL,ns,r,dim,2**dim if dim<40 else -1))
P("")
P("=== compare with measured ranks ===")
measured={(1,2):2,(1,3):2,(1,4):2,(2,2):32}
for k,v in measured.items():
    NL,ns,r,dim=res[k]
    P("  %-8s measured=%-8d   2^dim=%-10d  match=%s"%(str(k),v,2**dim,v==2**dim))
P("")
NL3,ns3,_,dim3=res[(3,2)]
P("=== d_s=3,L=2 : predicted rank = 2^%d = %d ; /2^24 = %.4f ==="%(dim3,2**dim3,2**dim3/2**24))
P("  CF144 measured nonzero fraction = 0.0833")
P("  => prediction %s"%("TOO SMALL (sampling said 8.3%)" if 2**dim3/2**24<0.05 else "consistent"))
P("")
P("=== direct test on d_s=2,L=2 ===")
d_s=2; L=2; ns,NL,sites,lid,tp=build(d_s,L)
P("  dimcheck: NL=%d (=d_s*L^d_s) ; plaq=%d (=C(d_s,2)*L^d_s) ; tp=%d"%(NL,comb(d_s,2)*ns,len(tp)))
assert NL==d_s*L**d_s and len(tp)==NL
D=np.zeros((1<<ns,NL))
for u0 in range(1<<ns):
    u0d=[(u0>>s)&1 for s in range(ns)]
    for (s1,s2,ll) in tp: D[u0,ll]+= 1.0 if u0d[s1]==u0d[s2] else -1.0
beta=0.7
COSH=np.cosh(beta*D); SINH=np.sinh(beta*D)
sc=abs(float(np.prod(COSH,axis=1).sum()))
def isnz(Ss):
    tot=np.ones(1<<ns)
    for l in range(NL): tot=tot*(SINH[:,l] if l in Ss else COSH[:,l])
    return abs(float(tot.sum()))>1e-9*sc
deg_rows=[]
for xs in sites:
    S=set()
    for a in range(d_s):
        S.add(lid(xs,a))
        z=list(xs); z[a]=(xs[a]-1)%L
        S.add(lid(z,a))
    deg_rows.append(S)
def even_deg(Ss): return all(len(Ss & r)%2==0 for r in deg_rows)
mism=0
for S in range(1<<NL):
    Ss=set(l for l in range(NL) if (S>>l)&1)
    if isnz(Ss)!=even_deg(Ss): mism+=1
P("  mismatches (lambda_S != 0) vs (even degree): %d / %d"%(mism,1<<NL))
P("  number with even degree: %d"%sum(1 for S in range(1<<NL) if even_deg(set(l for l in range(NL) if (S>>l)&1))))
OUT.close()
