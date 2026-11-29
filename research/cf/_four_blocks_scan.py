import numpy as np, io, sys, itertools
from math import comb
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_four_blocks_scan.out","w",encoding="utf-8")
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
from collections import defaultdict
coef=defaultdict(lambda: defaultdict(int))
nP=len(plaq)
for r in range(nP+1):
    for A in itertools.combinations(range(nP),r):
        B=0
        for p in A: B^=SP[p]
        coef[B][r]+=1
P("dimcheck: d_s=2 L=2 -> NL=%d plaq=%d N=%d"%(NL,len(plaq),N))
P("")
def buildW(beta):
    t=np.tanh(beta/2); tau=np.tanh(beta)
    def PB(B): return sum(v*t**k for k,v in coef[B].items()) if B in coef else 0.0
    W=np.zeros((N,N))
    for S in range(N):
        for Sp in range(N):
            acc=0.0
            for B in span:
                b1=PB(B); b2=PB(S^Sp^B)
                if b1==0 or b2==0: continue
                # F(S^B) = lambda_empty * tau^{|S^B|} only if S^B in ker d ; need numeric lambda_empty
                acc+= b1*b2   # placeholder; handled below
            W[S,Sp]=acc
    return None
# do it properly: use the exact formula with Fh from the kernel
def wht(a):
    a=a.copy(); n=a.size; h=1
    while h<n:
        v=a.reshape(-1,2,h); t=v[:,0,:]-v[:,1,:]; v[:,0,:]+=v[:,1,:]; v[:,1,:]=t; h*=2
    return a
tp=[]
for xs in sites:
    for a in range(d_s):
        y=list(xs); y[a]=(xs[a]+1)%L
        tp.append((idx[tuple(xs)],idx[tuple(y)],lid(xs,a)))
chi=np.zeros((N,N))
for S in range(N): chi[:,S]=np.array([(-1.0)**(bin(u&S).count("1")%2) for u in range(N)])
# boundary / ker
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
kerd=set()
for coefv in itertools.product([0,1],repeat=len(basis)):
    v=np.zeros(NL,dtype=np.int64)
    for i,c in enumerate(coefv):
        if c: v^=basis[i]
    kerd.add(int(sum(int(v[l])<<l for l in range(NL))))
seen=set(); cs=[]
for s in range(N):
    if s in seen: continue
    c=sorted([s^x for x in span]); cs.append(c); seen|=set(c)
inside=[i for i,c in enumerate(cs) if set(c)<=set(kerd)]
P("4 nonzeero blocks: %s (reps %s)"%(inside,[bin(cs[i][0]) for i in inside]))
P("")
P("%-6s %-14s %-40s %-40s"%("beta","lam0","coset29 spectrum /lam0","e^{-4b} series"))
for beta in (0.3,0.5,0.7,0.9,1.2):
    ii=np.arange(N,dtype=np.int64)
    F=np.zeros(N)
    for u0 in range(1<<ns):
        u0d=[(u0>>s)&1 for s in range(ns)]
        d=np.zeros(NL)
        for (s1,s2,ll) in tp: d[ll]+= 1.0 if u0d[s1]==u0d[s2] else -1.0
        arr=np.ones(1)
        for ll in range(NL):
            nn=arr.size; a=np.exp(beta*d[ll]); b=np.exp(-beta*d[ll])
            new=np.empty(2*nn); new[:nn]=arr*a; new[nn:]=arr*b; arr=new
        F+=arr
    Q=np.zeros(N)
    for pl in plaq:
        t=np.zeros(N,dtype=np.int64)
        for l in pl: t^=((ii>>l)&1)
        Q+=1.0-2.0*t.astype(np.float64); del t
    Q/=len(plaq); del ii
    Mf=np.exp(-beta/2*(len(plaq)-Q*len(plaq)))
    T=Mf[:,None]*F[np.arange(N)[None,:]^np.arange(N)[:,None]]*Mf[None,:]
    T=0.5*(T+T.T)
    W=(chi@T@chi)/N; W=0.5*(W+W.T)
    evW=np.sort(np.linalg.eigvalsh(W))[::-1]
    lam0=evW[0]
    ids=np.array(cs[[i for i in inside if i==29][0]])
    evb=np.sort(np.linalg.eigvalsh(W[np.ix_(ids,ids)]))[::-1]/lam0
    e4=np.exp(-4*beta)
    P("%-6.2f %-14.6e %-40s %-40s"%(beta,lam0,
        " ".join("%.10f"%x for x in evb),
        "1 %.10f x6 %.10f"%(e4,e4*e4)))
    del T,W
P("")
P("=== coset 5 and 24 block tops (relative to lam0) vs beta ===")
P("%-6s %-16s %-16s"%("beta","coset5 top/lam0","coset29 top/lam0"))
for beta in (0.3,0.5,0.7,0.9,1.2):
    ii=np.arange(N,dtype=np.int64)
    F=np.zeros(N)
    for u0 in range(1<<ns):
        u0d=[(u0>>s)&1 for s in range(ns)]
        d=np.zeros(NL)
        for (s1,s2,ll) in tp: d[ll]+= 1.0 if u0d[s1]==u0d[s2] else -1.0
        arr=np.ones(1)
        for ll in range(NL):
            nn=arr.size; a=np.exp(beta*d[ll]); b=np.exp(-beta*d[ll])
            new=np.empty(2*nn); new[:nn]=arr*a; new[nn:]=arr*b; arr=new
        F+=arr
    Q=np.zeros(N)
    for pl in plaq:
        t=np.zeros(N,dtype=np.int64)
        for l in pl: t^=((ii>>l)&1)
        Q+=1.0-2.0*t.astype(np.float64); del t
    Q/=len(plaq); del ii
    Mf=np.exp(-beta/2*(len(plaq)-Q*len(plaq)))
    T=Mf[:,None]*F[np.arange(N)[None,:]^np.arange(N)[:,None]]*Mf[None,:]
    T=0.5*(T+T.T)
    W=(chi@T@chi)/N; W=0.5*(W+W.T)
    evW=np.sort(np.linalg.eigvalsh(W))[::-1]
    lam0=evW[0]
    def topof(ci):
        ids=np.array(cs[ci]); return np.max(np.linalg.eigvalsh(W[np.ix_(ids,ids)]))/lam0
    P("%-6.2f %-16.10f %-16.10f"%(beta,topof([i for i in inside if i==5][0]),topof([i for i in inside if i==29][0])))
    del T,W
OUT.close()
