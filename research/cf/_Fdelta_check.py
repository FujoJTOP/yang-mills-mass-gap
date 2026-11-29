import numpy as np, io, sys
from math import comb
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_Fdelta_check.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): d_s=2, L=2 -> NL=d_s*L^d_s=8 ; plaq=C(2,2)*L^2=4 ; tp=8")
d_s=2; L=2; ns=L**d_s; NL=d_s*ns
assert NL==8 and comb(2,2)*ns==4
def sid(x,y): return x*L+y
def lid(x,y,a): return a*ns+sid(x%L,y%L)
tp=[]
for x in range(L):
    for y in range(L):
        for d,dd in enumerate(((1,0),(0,1))):
            tp.append((sid(x,y),sid((x+dd[0])%L,(y+dd[1])%L),lid(x,y,d)))
P("  NL=%d  tp=%d"% (NL,len(tp)))
P("  F[delta] = e^{-beta NL} sum_{u0 in {0,1}^{ns}} exp(beta sum_l d_l s_l)")
P("  where s_l = +-1 is delta at link l, and d_l = coeff of u0(site) in the time plaquette.")
P("")
def Fvec(beta):
    out=np.zeros(1<<NL)
    for u0 in range(1<<ns):
        u0d=[(u0>>s)&1 for s in range(ns)]
        d=np.zeros(NL)
        for (s1,s2,ll) in tp:
            d[ll]+= 1.0 if u0d[s1]==u0d[s2] else -1.0
        arr=np.ones(1)
        for ll in range(NL):
            a=np.exp(beta*d[ll]); b=np.exp(-beta*d[ll])
            nn=arr.size; new=np.empty(2*nn); new[:nn]=arr*a; new[nn:]=arr*b; arr=new
        out+=arr
    return out*np.exp(-beta*NL)
def popc(x): return bin(x).count("1")
for beta in (0.1,0.5,1.0,2.0):
    F=Fvec(beta)
    P("=== beta=%.2f ===  F[0]=%.10e"%(beta,F[0]))
    P("  %-6s %-8s %-18s %-18s %-14s %-14s"%("|delta|","count","F[mean]","F[min]","F/F0 mean","exp(-2b|d|)"))
    for k in range(0,6):
        idx=[i for i in range(1<<NL) if popc(i)==k]
        if not idx: continue
        vals=F[idx]/F[0]
        P("  %-6d %-8d %-18.6e %-18.6e %-14.6e %-14.6e"%(
            k,len(idx),vals.mean(),vals.min(),vals.mean(),np.exp(-2*beta*k)))
    P("  ratio F/F0: min=%.6e max=%.6e over all delta"%(np.min(F/F[0]),np.max(F/F[0])))
    P("")
P("=== reading ===")
P("  if F[delta]/F[0] is NOT ~ exp(-2 beta |delta|), then CF86's rate law r=2n+4|delta|")
P("  is stated in a different normalization and CF118/CF129/CF138 must be re-checked.")
OUT.close()
