import numpy as np, io, sys, itertools
from math import comb
import sympy as sp
from collections import defaultdict
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_psi_factor.out","w",encoding="utf-8")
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
W=sp.zeros(8,8)
for i,S in enumerate(span):
    for j,Sp in enumerate(span):
        acc=sp.Integer(0)
        for B in span:
            b1=PB(B); b2=PB(S^Sp^B)
            if b1==0 or b2==0: continue
            acc+= b1*b2*tau**popc(S^B)
        W[i,j]=sp.expand(acc)
P("dimcheck: d_s=2 L=2 -> NL=%d plaq=%d N=%d"%(NL,len(plaq),N))
cp=W.charpoly(x).as_expr()
cpf=sp.factor(cp)
P("")
P("char poly factored:")
P(str(cpf))
P("")
# extract factors
p=sp.Poly(cp,x)
P("degree = %d"%p.degree())
fac=sp.factor_list(cp)
P("factor_list:")
for (f,m) in fac[1]:
    P("   multiplicity %d : %s"%(m,sp.factor(f)))
P("")
# numeric roots at several beta to see pattern of Psi
P("=== Psi's roots (relative to W[0,0]) vs beta ===")
P("%-7s %-16s %-16s %-16s %-16s"%("beta","root1","root2","root3","4fold"))
for beta in (0.3,0.5,0.7,0.9,1.2):
    tv=sp.tanh(sp.Rational(1,2)*sp.Float(beta)); tauv=sp.tanh(sp.Float(beta))
    cpv=sp.Poly(cp.subs({t:tv,tau:tauv}),x)
    rts=np.sort(np.array([complex(r).real for r in sp.nroots(cpv)]))[::-1]
    lamtop=float(W[0,0].subs({t:tv,tau:tauv}).evalf())
    rel=rts/lamtop
    P("%-7.2f %-16.10f %-16.10f %-16.10f %-16.10f"%(beta,rel[0],rel[1],rel[2],rel[4]))
P("")
P("=== is Psi a product of two quadratics ? try sp.factor over Q(t,tau) ===")
# split off (x-x0)^4
x0=tau**4*(t**2-1)**4
quo=sp.simplify(sp.div(cp,(x-x0)**4,x)[0])
P("Psi(x) = %s"%sp.factor(quo))
P("")
P("Psi degree = %d"%sp.degree(quo,x))
P("Psi factored = %s"%sp.factor(quo))
P("")
P("=== does Psi have roots expressible simply? try rational substitution t=1/3,tau=1/2 ===")
sub={t:sp.Rational(1,3),tau:sp.Rational(1,2)}
qv=sp.Poly(sp.expand(quo.subs(sub)),x)
P("Psi at t=1/3,tau=1/2 : %s"%qv.as_expr())
P("roots: %s"%sp.nroots(qv))
OUT.close()
