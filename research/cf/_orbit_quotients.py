import numpy as np, io, sys, itertools
from math import comb
import sympy as sp
from collections import defaultdict
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_orbit_quotients.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
d_s=2; L=2; ns=L**d_s; NL=d_s*ns; N=1<<NL
sites=list(itertools.product(range(L),repeat=d_s))
idx={s:i for i,s in enumerate(sites)}
def lid(xs,a): return a*ns+idx[tuple(x%L for x in xs)]
plaq=[]
for xs in sites:
    e1=(1,0); e2=(0,1)
    plaq.append([lid(xs,0),lid(tuple(np.add(xs,e1)),1),lid(xs,1),lid(tuple(np.add(xs,e2)),0)])
assert NL==8 and comb(2,2)*ns==4
def maskof(pl):
    m=0
    for l in pl: m^=(1<<l)
    return m
SP=[maskof(pl) for pl in plaq]
span={0}
for s in SP: span |= {x^s for x in list(span)}
span=sorted(span)
def popc(x): return bin(x).count("1")
nP=len(plaq)
coef=defaultdict(lambda: defaultdict(int))
for r in range(nP+1):
    for A in itertools.combinations(range(nP),r):
        B=0
        for p in A: B^=SP[p]
        coef[B][r]+=1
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
kern=set()
for cv in itertools.product([0,1],repeat=len(basis)):
    v=np.zeros(NL,dtype=np.int64)
    for i,c in enumerate(cv):
        if c: v^=basis[i]
    kern.add(int(sum(int(v[l])<<l for l in range(NL))))
seen=set(); cs=[]
for s in range(N):
    if s in seen: continue
    c=sorted([s^x for x in span]); cs.append(c); seen|=set(c)
inside=[i for i,c in enumerate(cs) if set(c)<=set(kern)]
P("dimcheck: d_s=2 L=2 (3+1 dims): NL=%d plaq=%d tp=%d N=%d ; inside=%s"%(NL,len(plaq),NL,N,inside))
t,tau,x=sp.symbols('t tau x',positive=True)
def PB(B): return sp.Integer(0) if B not in coef else sum(v*t**k for k,v in coef[B].items())
def symW(ci):
    els=cs[ci]; W=sp.zeros(8,8)
    for i,S in enumerate(els):
        for j,Sp in enumerate(els):
            acc=sp.Integer(0)
            for B in span:
                b1=PB(B); b2=PB(S^Sp^B)
                if b1==0 or b2==0: continue
                if (S^B) not in kern: continue
                acc+= b1*b2*tau**popc(S^B)
            W[i,j]=sp.expand(acc)
    return W
for ci in (0,5):
    els=cs[ci]
    W=symW(ci)
    P("")
    P("=== coset %d (rep %s) orbits by popcount ==="%(ci,bin(els[0])))
    orbs={}
    for i,S in enumerate(els): orbs.setdefault(popc(S),[]).append(i)
    P("  orbits: %s"%{k:v for k,v in sorted(orbs.items())})
    keys=sorted(orbs)
    # check orbit-invariance: W[i,j] depends only on orbit(i),orbit(j)
    ok=True
    for a1 in keys:
        for b1 in keys:
            vals=set()
            for i in orbs[a1]:
                for j in orbs[b1]:
                    vals.add(sp.simplify(W[i,j]))
            if len(vals)!=1: ok=False; P("  NOT orbit-regular on (%s,%s): %s"%(a1,b1,vals))
    P("  orbit-regular? %s"%ok)
    if ok:
        Q=sp.zeros(len(keys),len(keys))
        for a1,k1 in enumerate(keys):
            for a2,k2 in enumerate(keys):
                rowsum=sum(sp.simplify(W[i,j]) for j in orbs[k2])
                Q[a1,a2]=sp.simplify(rowsum)     # block row sum per orbit
        P("  quotient 3x3 (row-sum per orbit):")
        P("    %s"%Q.tolist())
        cq=sp.factor(Q.charpoly(x).as_expr())
        P("  quotient charpoly factored: %s"%cq)
        # numeric compare: perron of Q vs perron of W
        for beta in (0.3,0.5,0.9):
            tv=sp.tanh(sp.Rational(1,2)*sp.Float(beta)); tauv=sp.tanh(sp.Float(beta))
            Wn=np.array(W.subs({t:tv,tau:tauv}).evalf(),dtype=float)
            Qn=np.array(Q.subs({t:tv,tau:tauv}).evalf(),dtype=float)
            P("    beta=%.2f perron(W)=%.10f perron(Q)=%.10f"%(beta,
                np.max(np.linalg.eigvalsh(0.5*(Wn+Wn.T))), np.max(np.linalg.eigvalsh(0.5*(Qn+Qn.T)))))
OUT.close()
