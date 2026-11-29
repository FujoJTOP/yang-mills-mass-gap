import numpy as np, io, sys, itertools
from math import comb
import sympy as sp
from collections import defaultdict
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_coset5_roots.out","w",encoding="utf-8")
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
kern=set()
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
for cv in itertools.product([0,1],repeat=len(basis)):
    v=np.zeros(NL,dtype=np.int64)
    for i,c in enumerate(cv):
        if c: v^=basis[i]
    kern.add(int(sum(int(v[l])<<l for l in range(NL))))
seen=set(); cs=[]
for s in range(N):
    if s in seen: continue
    c=sorted([s^x for x in span]); cs.append(c); seen|=set(c)
P("dimcheck: d_s=2 L=2 (3+1 dims): NL=%d plaq=%d tp=%d N=%d"%(NL,len(plaq),NL,N))
els=cs[5]
t,tau,x=sp.symbols('t tau x',positive=True)
def PB(B): return sp.Integer(0) if B not in coef else sum(v*t**k for k,v in coef[B].items())
W=sp.zeros(8,8)
for i,S in enumerate(els):
    for j,Sp in enumerate(els):
        acc=sp.Integer(0)
        for B in span:
            b1=PB(B); b2=PB(S^Sp^B)
            if b1==0 or b2==0: continue
            acc+= b1*b2*tau**popc(S^B)
        W[i,j]=sp.expand(acc)
cp=W.charpoly(x).as_expr()
fac=sp.factor_list(cp)
P("")
P("=== coset 5 charpoly factor_list ===")
for (f,m) in fac[1]:
    P("  mult %d : %s"%(m,sp.factor(f)))
# isolate the quadratic
quad=None
for (f,m) in fac[1]:
    if sp.degree(f,x)==2: quad=sp.expand(f)
P("")
P("=== the quadratic factor Psi_2 ===")
P("Psi_2 = %s"%quad)
# extract coefficients
c2=sp.expand(quad).coeff(x,2); c1=sp.expand(quad).coeff(x,1); c0=sp.expand(quad).coeff(x,0)
P("  a2 = %s"%c2)
P("  a1 = %s"%c1)
P("  a0 = %s"%c0)
P("")
P("=== discriminant ===")
disc=sp.factor(sp.expand(c1**2-4*c2*c0))
P("disc = %s"%disc)
P("")
P("=== roots (exact) ===")
rts=sp.solve(sp.Eq(quad,0),x)
for rr in rts:
    P("  root = %s"%sp.simplify(rr))
P("")
P("=== numeric check vs CF171 ===")
P("%-6s %-24s %-24s"%("beta","Psi_2 roots / lam0","measured top & second"))
for beta in (0.3,0.5,0.7,0.9,1.2,1.5):
    tv=sp.tanh(sp.Rational(1,2)*sp.Float(beta)); tauv=sp.tanh(sp.Float(beta))
    Wn=np.array(W.subs({t:tv,tau:tauv}).evalf(),dtype=float)
    ev=np.sort(np.linalg.eigvalsh(0.5*(Wn+Wn.T)))[::-1]
    qv=sp.expand(quad.subs({t:tv,tau:tauv}))
    r2=np.sort(np.array([complex(z).real for z in sp.nroots(sp.Poly(qv,x))]))[::-1]
    P("%-6.2f %-24s %-24s"%(beta," ".join("%.10f"%(z/ev[0]) for z in r2)," ".join("%.10f"%(z/ev[0]) for z in ev[:2])))
P("")
P("=== closed forms of the explicit eigenvalues, as functions of t ===")
P("  tau^2 (t^2-1)^4 = %s"%sp.factor(tau**2*(t**2-1)**4))
P("  tau^4 (t^2-1)^4 = %s"%sp.factor(tau**4*(t**2-1)**4))
P("  tau^6 (t^2-1)^4 = %s"%sp.factor(tau**6*(t**2-1)**4))
OUT.close()
