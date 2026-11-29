import numpy as np, io, sys, itertools
from math import comb
import sympy as sp
from collections import defaultdict
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_coset0_quartic.out","w",encoding="utf-8")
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
els=cs[0]
t,tau,x=sp.symbols('t tau x',positive=True)
def PB(B): return sp.Integer(0) if B not in coef else sum(v*t**k for k,v in coef[B].items())
W=sp.zeros(8,8)
for i,S in enumerate(els):
    for j,Sp in enumerate(els):
        acc=sp.Integer(0)
        for B in span:
            b1=PB(B); b2=PB(S^Sp^B)
            if b1==0 or b2==0: continue
            if (S^B) not in kern: continue
            acc+= b1*b2*tau**popc(S^B)
        W[i,j]=sp.expand(acc)
cp=W.charpoly(x).as_expr()
fac=sp.factor_list(cp)
P("")
P("coset 0 charpoly factors:")
for (f,m) in fac[1]:
    P("  mult %d  degree %d"%(m,sp.degree(f,x) if sp.Poly(f,x) is not None else -1))
quartic=None
for (f,m) in fac[1]:
    ex=sp.expand(f)
    if ex.coeff(x,4)!=0: quartic=ex
P("")
P("=== quartic Psi (coset 0) ===")
P("Psi = %s"%quartic)
c4=sp.expand(quartic).coeff(x,4); c3=sp.expand(quartic).coeff(x,3)
c2=sp.expand(quartic).coeff(x,2); c1=sp.expand(quartic).coeff(x,1); c0=sp.expand(quartic).coeff(x,0)
P("")
P("c4 = %s"%sp.factor(c4))
P("c3 = %s"%sp.factor(c3))
P("c2 = %s"%sp.factor(c2))
P("c1 = %s"%sp.factor(c1))
P("c0 = %s"%sp.factor(c0))
P("")
P("=== attempt: Psi = (x^2+p x+q)(x^2+r x+s) ? ===")
p,r,q,s=sp.symbols('p r q s')
sol=sp.solve([sp.Eq(p+r,c3),sp.Eq(p*r+q+s,c2),sp.Eq(p*s+q*r,c1),sp.Eq(q*s,c0)],[p,r,q,s],dict=True)
P("number of solutions: %d"%len(sol))
for so in sol[:2]:
    P("  p=%s"%(sp.factor(so[p])))
    P("  r=%s"%(sp.factor(so[r])))
    P("  q=%s"%(sp.factor(so[q])))
    P("  s=%s"%(sp.factor(so[s])))
P("")
P("=== numeric Perron roots and m_phys ===")
import math
P("%-6s %-20s %-20s %-16s"%("beta","Perron(c0)","Perron(c5)","m_phys=-ln(c5/c0)"))
for beta in (0.3,0.5,0.7,0.9,1.2,1.5):
    tv=sp.tanh(sp.Rational(1,2)*sp.Float(beta)); tauv=sp.tanh(sp.Float(beta))
    Wn=np.array(W.subs({t:tv,tau:tauv}).evalf(),dtype=float)
    p0=np.max(np.linalg.eigvalsh(0.5*(Wn+Wn.T)))
    # coset5 perron from its quadratic
    S=float((tauv**6+tauv**2)*((tv*tv)**4+1)+(12*tauv**6+32*tauv**4+12*tauv**2)*((tv*tv)**3+tv*tv)+(38*tauv**6+64*tauv**4+38*tauv**2)*(tv*tv)**2)
    d4=float(tauv**4*(tv**2-1)**4)
    p5=(S+math.sqrt(S*S-4*d4*d4))/2
    P("%-6.2f %-20.10f %-20.10f %-16.10f"%(beta,p0,p5,-math.log(p5/p0)))
OUT.close()
