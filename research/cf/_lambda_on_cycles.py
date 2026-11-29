import numpy as np, io, sys, itertools
from math import comb
from collections import Counter
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_lambda_on_cycles.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck: d_s=3, L=2 -> NL=24 ; plaq=24 ; tp=24")
d_s=3; L=2; ns=L**d_s; NL=d_s*ns
assert NL==24 and comb(3,2)*ns==24
sites=list(itertools.product(range(L),repeat=d_s))
idx={s:i for i,s in enumerate(sites)}
def sidv(xs): return idx[tuple(x%L for x in xs)]
def lid(xs,a): return a*ns+idx[tuple(x%L for x in xs)]
tp=[]
for xs in sites:
    for a in range(d_s):
        y=list(xs); y[a]=(xs[a]+1)%L
        tp.append((sidv(xs),sidv(y),lid(xs,a)))
D=np.zeros((1<<ns,NL))
for u0 in range(1<<ns):
    u0d=[(u0>>s)&1 for s in range(ns)]
    for (s1,s2,ll) in tp: D[u0,ll]+= 1.0 if u0d[s1]==u0d[s2] else -1.0
beta=0.7
COSH=np.cosh(beta*D); SINH=np.sinh(beta*D)
def lam(mask):
    tot=np.ones(1<<ns)
    for l in range(NL): tot=tot*(SINH[:,l] if ((mask>>l)&1) else COSH[:,l])
    return float(tot.sum())
lam0=lam(0)
P("  lambda_empty = %.10e"%lam0)
# plaquette boundaries
plaq=[]
for xs in sites:
    for (a,b) in ((0,1),(0,2),(1,2)):
        e1=[0,0,0]; e2=[0,0,0]; e1[a]=1; e2[b]=1
        plaq.append([lid(xs,a),lid(tuple(np.add(xs,e1)),b),
                     lid(xs,b),lid(tuple(np.add(xs,e2)),a)])
P("")
P("=== single-plaquette boundaries (are they all equal? homologous to empty) ===")
vals=[]
for i,pl in enumerate(plaq):
    m=0
    for l in pl: m^= (1<<l)
    vals.append(lam(m))
P("  distinct values among 24 plaquettes: %s"%sorted(set("%.10e"%v for v in vals)))
P("  ratio to lambda_empty: %.6f"%(vals[0]/lam0))
P("")
P("=== kernel basis, and lambda on each basis cycle ===")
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
basis=[]
for fc in free:
    v=np.zeros(NL,dtype=np.int64); v[fc]=1
    for i,pc in enumerate(piv):
        if M[i,fc]==1: v[pc]^=1
    basis.append(v)
P("  basis weights: %s"%[int(b.sum()) for b in basis])
P("  lambda on basis vectors / lambda_empty :")
for i,b in enumerate(basis):
    m=int(sum(int(b[l])<<l for l in range(NL)))
    P("    b%-2d weight=%-2d  lambda/lambda0 = %.8f"%(i,int(b.sum()),lam(m)/lam0))
P("")
P("=== random cycles: histogram of lambda/lambda0 ===")
rng=np.random.default_rng(5)
rs=[]
for _ in range(400):
    coef=rng.integers(0,2,size=len(basis))
    v=np.zeros(NL,dtype=np.int64)
    for i,c in enumerate(coef):
        if c: v^=basis[i]
    m=int(sum(int(v[l])<<l for l in range(NL)))
    rs.append((int(v.sum()),lam(m)/lam0))
rs_arr=np.array([x[1] for x in rs])
P("  n=%d  min=%.8f  max=%.8f  #distinct(6dp)=%d"%(len(rs),rs_arr.min(),rs_arr.max(),len(set(np.round(rs_arr,6)))))
P("  by weight:")
for w in sorted(set(x[0] for x in rs)):
    sub=[x[1] for x in rs if x[0]==w]
    P("    |S|=%-3d n=%-4d mean=%.8f  min=%.8f  max=%.8f"%(w,len(sub),np.mean(sub),min(sub),max(sub)))
P("")
P("=== reading ===")
P("  if plaquette boundaries differ from empty, lambda_S is NOT purely homological.")
P("  the weight-dependence above shows what it DOES depend on.")
OUT.close()
