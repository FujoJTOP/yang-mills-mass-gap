import numpy as np, io, sys, itertools, math
from math import comb
import sympy as sp
from collections import defaultdict
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_mphys_closed_final.out","w",encoding="utf-8")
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
                acc+= b1*b2*tau**popc(S^B)
            W[i,j]=sp.expand(acc)
    return W
# need cs, so build before use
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
P("dimcheck: d_s=2 L=2 (space 2 -> 3+1 dims): NL=%d plaq=%d tp=%d N=%d ; inside=%s"%(NL,len(plaq),NL,N,inside))
P("")
W0=symW(0)
cp=sp.expand(W0.charpoly(x).as_expr())
P("extracting coefficients by differentiation (robust)...")
def coefof(k):
    return sp.factor(sp.simplify(sp.diff(cp,x,k).subs(x,0)/sp.factorial(k)))
c4=coefof(4); c3=coefof(3); c2=coefof(2)
P("c4 = %s"%c4)
P("c3 = %s"%c3)
P("c2 = %s"%c2)
x0=tau**4*(t**2-1)**4
P("")
P("x0 = tau^4 (t^2-1)^4")
P("=== claim: Psi = (x^2+a x+x0^2)(x^2+b x+x0^2),  a+b=c3, ab=c2-2x0^2 ===")
ab=sp.factor(sp.simplify(c2-2*x0**2))
P("a+b = c3 = %s"%c3)
P("ab   = c2 - 2 x0^2 = %s"%ab)
disc=sp.factor(sp.simplify(c3**2-4*ab))
P("disc = (a-b)^2 = %s"%disc)
P("")
P("=== exact roots of the two quadratics ===")
a_s=(c3+sp.sqrt(disc))/2; b_s=(c3-sp.sqrt(disc))/2
P("a = (c3+sqrt(disc))/2 ; b = (c3-sqrt(disc))/2")
P("roots: (-a +/- sqrt(a^2-4 x0^2))/2 and (-b +/- sqrt(b^2-4 x0^2))/2")
P("")
P("=== numeric verification: top0, top5, m_phys ===")
# coset5 quadratic: x^2 - S x + x0^2
def Sf(tv,tauv):
    u=tv*tv
    return ((tauv**6+tauv**2)*(u**4+1) + (12*tauv**6+32*tauv**4+12*tauv**2)*(u**3+u)
            + (38*tauv**6+64*tauv**4+38*tauv**2)*u**2)
# numeric block tops from matrices (ground truth)
def numtop(ci,beta):
    tv=np.tanh(beta/2); tauv=np.tanh(beta)
    def PBl(B): return sum(v*tv**k for k,v in coef[B].items()) if B in coef else 0.0
    els=cs[ci]; W=np.zeros((8,8))
    for i,S in enumerate(els):
        for j,Sp in enumerate(els):
            acc=0.0
            for B in span:
                b1=PBl(B); b2=PBl(S^Sp^B)
                if b1==0 or b2==0: continue
                acc+= b1*b2*tauv**popc(S^B)
            W[i,j]=acc
    return np.max(np.linalg.eigvalsh(0.5*(W+W.T)))
P("%-6s %-20s %-20s %-18s %-18s"%("beta","top0 (matrix)","top0 (closed)","top5 (closed)","m_phys closed"))
mq=[]
for beta in (0.2,0.3,0.5,0.7,0.9,1.2,1.5,2.0):
    tv=float(sp.tanh(sp.Rational(1,2)*sp.Float(beta))); tauv=float(sp.tanh(sp.Float(beta)))
    x0v=tauv**4*(tv**2-1)**4
    c3v=float(sp.sympify(c3).subs({t:tv,tau:tauv}))
    abv=float(sp.sympify(ab).subs({t:tv,tau:tauv}))
    discv=c3v*c3v-4*abv
    if discv<0: P("beta=%.2f disc<0"%beta); continue
    a=(c3v+math.sqrt(discv))/2; b=(c3v-math.sqrt(discv))/2
    def big(root):
        d=root*root-4*x0v*x0v
        return (-root+math.sqrt(d))/2 if d>0 else float('nan')
    top0c=max(big(a),big(b))
    Sv=Sf(tv,tauv); top5c=(Sv+math.sqrt(Sv*Sv-4*x0v*x0v))/2
    m=-math.log(top5c/top0c)
    t0m=numtop(0,beta); t5m=numtop(5,beta)
    P("%-6.2f %-20.10f %-20.10f %-18.10f %-18.10f"%(beta,t0m,top0c,top5c,m))
    P("        measured: top5/top0 = %.10f -> m_phys = %.10f"%(t5m/t0m,-math.log(t5m/t0m)))
    mq.append((beta,m,-math.log(t5m/t0m)))
P("")
P("=== FINAL: closed form vs measured m_phys ===")
for (b,m,mm) in mq:
    P("  beta=%.2f  closed=%.10f  measured=%.10f  diff=%.2e"%(b,m,mm,abs(m-mm)))
OUT.close()
