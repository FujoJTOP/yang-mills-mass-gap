import numpy as np, io, sys, itertools
from math import comb
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_exact_spectrum.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck: d_s=3, L=2 -> NL=24 ; plaq=24 ; tp=24   (and d_s=2,L=2 -> NL=8,plaq=4,tp=8)")
def build(d_s,L):
    ns=L**d_s; NL=d_s*ns
    sites=list(itertools.product(range(L),repeat=d_s))
    idx={s:i for i,s in enumerate(sites)}
    def sidv(xs): return idx[tuple(x%L for x in xs)]
    def lid(xs,a): return a*ns+idx[tuple(x%L for x in xs)]
    tp=[]
    for xs in sites:
        for a in range(d_s):
            y=list(xs); y[a]=(xs[a]+1)%L
            tp.append((sidv(xs),sidv(y),lid(xs,a)))
    A=np.zeros((ns,NL),dtype=np.int64)
    for v,xs in enumerate(sites):
        for a in range(d_s):
            A[v,lid(xs,a)]^=1
            z=list(xs); z[a]=(xs[a]-1)%L
            A[v,lid(z,a)]^=1
    return ns,NL,sites,lid,tp,A
def kernel(A,ns,NL):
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
    return basis
def run(d_s,L,betas):
    ns,NL,sites,lid,tp,A=build(d_s,L)
    assert NL==d_s*L**d_s and len(tp)==NL
    P("=== d_s=%d L=%d : NL=%d ns=%d plaq=%d tp=%d ==="%(d_s,L,NL,ns,comb(d_s,2)*ns,len(tp)))
    D=np.zeros((1<<ns,NL))
    for u0 in range(1<<ns):
        u0d=[(u0>>s)&1 for s in range(ns)]
        for (s1,s2,ll) in tp: D[u0,ll]+= 1.0 if u0d[s1]==u0d[s2] else -1.0
    basis=kernel(A,ns,NL)
    P("  dim ker partial = %d  (predicted NL-ns+1 = %d)"%(len(basis),NL-ns+1))
    P("  basis weights: %s"%[int(b.sum()) for b in basis])
    # pick representative cycles of each achievable weight: use random combos, keep one per |S|
    rng=np.random.default_rng(3)
    reps={}
    reps[0]=np.zeros(NL,dtype=np.int64)
    for _ in range(6000):
        coef=rng.integers(0,2,size=len(basis))
        v=np.zeros(NL,dtype=np.int64)
        for i,c in enumerate(coef):
            if c: v^=basis[i]
        w=int(v.sum())
        if w not in reps: reps[w]=v
    P("  representative weights found: %s"%sorted(reps.keys()))
    P("")
    P("  %-6s %-8s %-22s %-22s %-14s"%("beta","|S|","lambda_S/lambda_0","tanh(beta)^|S|","rel diff"))
    maxrel=0.0
    for beta in betas:
        COSH=np.cosh(beta*D); SINH=np.sinh(beta*D)
        def lam(v):
            tot=np.ones(1<<ns)
            for l in range(NL): tot=tot*(SINH[:,l] if v[l] else COSH[:,l])
            return float(tot.sum())
        l0=lam(reps[0])
        for w in sorted(reps.keys()):
            r=lam(reps[w])/l0
            pred=np.tanh(beta)**w
            rel=abs(r-pred)/max(abs(pred),1e-300) if pred!=0 else abs(r)
            maxrel=max(maxrel,rel)
            P("  %-6.2f %-8d %-22.12e %-22.12e %-14.2e"%(beta,w,r,pred,rel))
        P("")
    P("  MAX RELATIVE DEVIATION over all tested (beta,|S|) : %.3e"%maxrel)
    P("")
run(2,2,(0.3,0.7,1.2,2.0))
run(3,2,(0.3,0.7,1.2))
OUT.close()
