import numpy as np, io, sys
from math import comb
from collections import defaultdict
from fractions import Fraction
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_K_psd_exact.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): d_s=2, L=2 -> NL=8 ; plaq=4 ; tp=8")
d_s=2; L=2; ns=L**d_s; NL=d_s*ns
assert NL==8 and comb(2,2)*ns==4
def sid(x,y): return x*L+y
def lid(x,y,a): return a*ns+sid(x%L,y%L)
tp=[]
for x in range(L):
    for y in range(L):
        for d,dd in enumerate(((1,0),(0,1))):
            tp.append((sid(x,y),sid((x+dd[0])%L,(y+dd[1])%L),lid(x,y,d)))
def dvec(u0):
    u0d=[(u0>>s)&1 for s in range(ns)]
    d=np.zeros(NL)
    for (s1,s2,ll) in tp: d[ll]+= 1.0 if u0d[s1]==u0d[s2] else -1.0
    return d
P("")
P("EXACT Laurent polynomial in x=e^beta.  cosh(beta d)= (x^d+x^-d)/2 ; sinh = (x^d-x^-d)/2.")
P("lambda_S = 2^N e^{-beta N} sum_{u0} prod_l [cosh or sinh](beta d_l)")
P("         = sum_{u0} prod_l [ (x^d +- x^-d) ] * 2^{N - #factors}   ... handled symbolically below")
def poly_mul(a,b):
    r=defaultdict(int)
    for k1,v1 in a.items():
        for k2,v2 in b.items(): r[k1+k2]+=v1*v2
    return dict(r)
def poly_add(a,b):
    r=defaultdict(int,a)
    for k,v in b.items(): r[k]+=v
    return {k:v for k,v in r.items() if v!=0}
def e_pow(k): return {k:1}
def cosh_poly(d):
    if d==0: return {0:1}
    return { d:Fraction(1,2), -d:Fraction(1,2)}
def sinh_poly(d):
    if d==0: return {}
    return { d:Fraction(1,2), -d:Fraction(-1,2)}
def lam_poly(Sset):
    total={}
    for u0 in range(1<<ns):
        d=dvec(u0)
        pr={0:Fraction(1)}
        for l in range(NL):
            f = sinh_poly(int(d[l])) if l in Sset else cosh_poly(int(d[l]))
            pr=poly_mul(pr,f)
            if not pr: break
        total=poly_add(total,pr)
    # multiply by 2^N e^{-beta N}: the 2^N cancels the 2^-N from cosh/sinh halves when all factors are nonzero,
    # but zero-d links give cosh=1 (no halving). we keep the literal prefactor.
    scale=2**NL
    return {k:v*scale for k,v in total.items()}
def shift_and_eval(p,N):
    # lambda_S * e^{-beta N}: multiply by x^{-N}
    return {k-N:v for k,v in p.items()}
P("")
neg_count=0; zero_count=0; pos_count=0
records=[]
for S in range(1<<NL):
    Sset={l for l in range(NL) if (S>>l)&1}
    p=lam_poly(Sset)
    q=shift_and_eval(p,NL)
    if not q:
        zero_count+=1; records.append((S,Sset,None,None)); continue
    # q[k] = coeff of x^k ; evaluate at a few beta and check sign
    bad=False
    for beta in (0.05,0.2,0.5,1.0,2.0,4.0):
        val=sum(v*np.exp(k*beta) for k,v in q.items())
        if val < -1e-9*max(abs(x) for x in [sum(abs(v)*np.exp(k*beta) for k,v in q.items())]):
            bad=True; break
    if bad: neg_count+=1; records.append((S,Sset,"NEG",q))
    else: pos_count+=1; records.append((S,Sset,"POS",q))
P("=== exact sign census over all 2^%d = %d characters ==="%(NL,1<<NL))
P("  zero : %d"%zero_count)
P("  pos  : %d"%pos_count)
P("  NEG  : %d"%neg_count)
P("")
P("=== zero set: distribution of |S| ===")
from collections import Counter
c=Counter(bin(S).count("1") for (S,Ss,tag,q) in records if tag is None)
P("  "+str(dict(sorted(c.items()))))
P("=== NEG set: distribution of |S| ===")
cn=Counter(bin(S).count("1") for (S,Ss,tag,q) in records if tag=="NEG")
P("  "+str(dict(sorted(cn.items()))))
if neg_count:
    P("")
    P("  first few NEG characters:")
    shown=0
    for (S,Ss,tag,q) in records:
        if tag=="NEG" and shown<5:
            P("    S=%s  poly=%s"%(sorted(Ss),dict(sorted(q.items()))))
            shown+=1
P("")
P("=== reading ===")
P("  zero characters are exactly the kernel of K.")
P("  any NEG character makes K NOT positive semidefinite.")
OUT.close()
