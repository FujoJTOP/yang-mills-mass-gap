import numpy as np, io, sys, itertools
from math import comb
import sympy as sp
from collections import defaultdict
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_eigenvalues_closed.out","w",encoding="utf-8")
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
cp=sp.factor(W.charpoly(x).as_expr())
P("dimcheck: d_s=2 L=2 -> NL=%d plaq=%d N=%d"%(NL,len(plaq),N))
P("")
P("=== W[0,0] (the block top, since block is nonneg and PF) ===")
P("W[0,0] = %s"%W[0,0])
P("")
P("=== factored char poly: the repeated quartic root ===")
x0=tau**4*(t**2-1)**4
P("x0 = tau^4 (t^2-1)^4 = %s"%sp.factor(x0))
P("")
P("check: substitute beta=0.5 and compare x0/lambda_top with the 4-fold eigenvalue")
for beta in (0.5,0.9):
    tv=sp.tanh(sp.Rational(1,2)*sp.Float(beta)); tauv=sp.tanh(sp.Float(beta))
    lamtop=float(W[0,0].subs({t:tv,tau:tauv}).evalf())
    x0v=float(x0.subs({t:tv,tau:tauv}).evalf())
    Wn=np.array(W.subs({t:tv,tau:tauv}).evalf(),dtype=float)
    ev=np.sort(np.linalg.eigvalsh(0.5*(Wn+Wn.T)))[::-1]
    P("beta=%.2f : lambda_top=%.10e  x0=%.10e  x0/lambda_top=%.10f"%(beta,lamtop,x0v,x0v/lamtop))
    P("          block spectrum rel lambda_top: %s"%(" ".join("%.10f"%(y/ev[0]) for y in ev)))
    P("          4-fold eigenvalue in spectrum   : %.10f"%ev[4])
P("")
P("=== try: is the 4-fold eigenvalue exactly x0, or x0 times something ? ===")
for beta in (0.5,0.9):
    tv=sp.tanh(sp.Rational(1,2)*sp.Float(beta)); tauv=sp.tanh(sp.Float(beta))
    Wn=np.array(W.subs({t:tv,tau:tauv}).evalf(),dtype=float)
    ev=np.sort(np.linalg.eigvalsh(0.5*(Wn+Wn.T)))[::-1]
    x0v=float(x0.subs({t:tv,tau:tauv}).evalf())
    P("beta=%.2f : ev[4]=%.10e ; x0=%.10e ; ratio=%.10f"%(beta,ev[4],x0v,ev[4]/x0v))
OUT.close()
