import numpy as np, io, sys
from math import comb
from collections import defaultdict, Counter
from fractions import Fraction
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_rank_pattern.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
def build(d_s,L):
    ns=L**d_s; NL=d_s*ns
    def sid(*xs):
        r=0
        for v in xs: r=r*L+v
        return r
    def lid(xs,a): return a*ns+sid(*[(xs[i]%L) for i in range(d_s)])
    tp=[]
    import itertools
    for xs in itertools.product(range(L),repeat=d_s):
        for d in range(d_s):
            y=list(xs); y[d]=(xs[d]+1)%L
            tp.append((sid(*xs),sid(*y),lid(xs,d)))
    return ns,NL,tp
def poly_mul(a,b):
    r=defaultdict(int)
    for k1,v1 in a.items():
        for k2,v2 in b.items(): r[k1+k2]+=v1*v2
    return dict(r)
def poly_add(a,b):
    r=defaultdict(int,a)
    for k,v in b.items(): r[k]+=v
    return {k:v for k,v in r.items() if v!=0}
def cosh_poly(d):
    if d==0: return {0:1}
    return { d:Fraction(1,2), -d:Fraction(1,2)}
def sinh_poly(d):
    if d==0: return {}
    return { d:Fraction(1,2), -d:Fraction(-1,2)}
def analyse(d_s,L,tag):
    ns,NL,tp=build(d_s,L)
    check_plaq=comb(d_s,2)*ns
    P("--- %s : d_s=%d L=%d  ns=%d NL=%d plaq=%d ---"%(tag,d_s,L,ns,NL,check_plaq))
    P("    dimcheck: NL=d_s*L^d_s=%d ; plaq=C(d_s,2)*L^d_s=%d ; tp=%d"%(NL,check_plaq,len(tp)))
    assert NL==d_s*L**d_s and len(tp)==NL
    def dvec(u0):
        u0d=[(u0>>s)&1 for s in range(ns)]
        d=np.zeros(NL)
        for (s1,s2,ll) in tp: d[ll]+= 1.0 if u0d[s1]==u0d[s2] else -1.0
        return d
    D=[dvec(u) for u in range(1<<ns)]
    zeros=[]; neg=[]; pos=[]; vals={}
    for S in range(1<<NL):
        total={}
        for d in D:
            pr={0:Fraction(1)}
            for l in range(NL):
                f = sinh_poly(int(d[l])) if ((S>>l)&1) else cosh_poly(int(d[l]))
                pr=poly_mul(pr,f)
                if not pr: break
            total=poly_add(total,pr)
        scaled={k-NL:v*(2**NL) for k,v in total.items()}
        if not scaled: zeros.append(S)
        else:
            bad=False
            for beta in (0.05,0.3,1.0,2.0,5.0):
                val=sum(v*np.exp(k*beta) for k,v in scaled.items())
                if val < -1e-9: bad=True; break
            (neg if bad else pos).append(S)
            vals[S]=scaled
    P("    zero=%d  pos=%d  NEG=%d   rank=%d  dimker=%d"%(len(zeros),len(pos),len(neg),len(pos),len(zeros)))
    cs=Counter(bin(S).count("1") for S in zeros)
    P("    zero |S| distribution: "+str(dict(sorted(cs.items()))))
    cp=Counter(bin(S).count("1") for S in pos)
    P("    pos  |S| distribution: "+str(dict(sorted(cp.items()))))
    P("")
    return zeros,pos,neg,vals,NL
res={}
for (d_s,L,tag) in ((1,2,"d1L2"),(1,3,"d1L3"),(1,4,"d1L4"),(2,2,"d2L2")):
    try:
        res[tag]=analyse(d_s,L,tag)
    except MemoryError:
        P("  %s: MemoryError, skipped"%tag)
P("=== pattern of rank ===")
for tag,(z,p,n,v,NL) in res.items():
    P("  %-6s NL=%-3d rank=%-8d log2(rank)=%.4f  dimker=%d"%(
        tag,NL,len(p),np.log2(len(p)) if len(p)>0 else -1,len(z)))
P("")
P("=== the 32 nonzero characters for d2L2 (|S| distribution already shown) ===")
z,p,n,v,NL=res["d2L2"]
P("  first 32 nonzero S as sorted index lists:")
for S in p[:32]:
    P("    %s"%sorted([l for l in range(NL) if (S>>l)&1]))
OUT.close()
