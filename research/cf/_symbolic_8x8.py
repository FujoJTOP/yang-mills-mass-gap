import numpy as np, io, sys, itertools
from math import comb
import sympy as sp
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_symbolic_8x8.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
d_s=2; L=2; ns=L**d_s; NL=d_s*ns; N=1<<NL
assert NL==8 and comb(2,2)*ns==4
sites=list(itertools.product(range(L),repeat=d_s))
idx={s:i for i,s in enumerate(sites)}
def lid(xs,a): return a*ns+idx[tuple(x%L for x in xs)]
plaq=[]
for xs in sites:
    e1=(1,0); e2=(0,1)
    plaq.append([lid(xs,0),lid(tuple(np.add(xs,e1)),1),lid(xs,1),lid(tuple(np.add(xs,e2)),0)])
P("dimcheck: d_s=2 L=2 -> NL=%d plaq=%d N=%d"%(NL,len(plaq),N))
assert len(plaq)==comb(d_s,2)*ns
def maskof(pl):
    m=0
    for l in pl: m^=(1<<l)
    return m
SP=[maskof(pl) for pl in plaq]
span={0}
for s in SP: span |= {x^s for x in list(span)}
span=sorted(span)
P("SP = %s"%[bin(x) for x in SP])
P("span = %s"%[bin(x) for x in span])
# m_hat(B) as polynomial in t:  c^{N_P} sum_{A: S_A=B} t^{|A|}
from collections import defaultdict
coef=defaultdict(lambda: defaultdict(int))   # coef[B][k] = #subsets A with |A|=k and S_A=B
nP=len(plaq)
for r in range(nP+1):
    for A in itertools.combinations(range(nP),r):
        B=0
        for p in A: B^=SP[p]
        coef[B][r]+=1
P("")
P("m_hat(B) = c^4 * P_B(t) ; the polynomials P_B (nonzero B only):")
for B in span:
    if B in coef:
        P("   B=%-12s P_B(t) = %s"%(bin(B)," + ".join("%d t^%d"%(v,k) for k,v in sorted(coef[B].items()))))
    else:
        P("   B=%-12s P_B = 0"%bin(B))
# check: every B in span should be hit
P("")
P("all span elements hit? %s"%all(B in coef for B in span))
P("total subsets = %d = 2^4 ?"%sum(sum(v.values()) for v in coef.values()))
# symbolic W on the block: S,S' in span (coset containing 0)
t,tau=lambda: None,None
tsym=sp.symbols('t',positive=True)
tausym=sp.symbols('tau',positive=True)
def popc(x): return bin(x).count("1")
# Build W as 8x8 with entries = sum_B P_B(t) * P_{S^S'^B}(t) * tau^{|S^B|}
P("")
P("building symbolic 8x8 block ...")
W=sp.zeros(8,8)
spanidx={B:i for i,B in enumerate(span)}
for i,S in enumerate(span):
    for j,Sp in enumerate(span):
        acc=0
        for B in span:
            PB=sum(v*tsym**k for k,v in coef[B].items()) if B in coef else 0
            B2=S^Sp^B
            PB2=sum(v*tsym**k for k,v in coef[B2].items()) if B2 in coef else 0
            if PB==0 or PB2==0: continue
            acc+= PB*PB2*tausym**popc(S^B)
        W[i,j]=sp.expand(acc)
P("done. W is symmetric? %s"%(W==W.T))
P("")
P("W[0,0] = %s"%W[0,0])
P("")
P("characteristic polynomial (in lambda), as polynomial in t,tau ... this may be large")
lam=sp.symbols('lambda')
# Try numeric specialization instead: set t,tau from beta and compare with numeric block
for beta in (0.5,0.9):
    tv=sp.N(sp.tanh(sp.Rational(1,2)*sp.Float(beta)))
    tauv=sp.N(sp.tanh(sp.Float(beta)))
    Wnum=np.array(W.subs({tsym:tv,tausym:tauv}).evalf(),dtype=float)
    ev=np.sort(np.linalg.eigvalsh(0.5*(Wnum+Wnum.T)))[::-1]
    P("beta=%.2f : symbolic-evaluated block spectrum = %s"%(beta," ".join("%.10f"%(x/ev[0]) for x in ev)))
P("")
P("=== reference (from CF163): beta=0.5 -> 1, 0.2365463372x3, 0.0312187568x3, 0.0073846826 ===")
OUT.close()
