import numpy as np, io, sys, itertools
from math import comb
from collections import defaultdict
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_blockprefactor.out","w",encoding="utf-8")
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
def sym_block(ci,beta):
    """build W on coset ci with F-hat = tau^{|S^B|} (lambda_empty and c^8 dropped)"""
    tv=np.tanh(beta/2); tauv=np.tanh(beta)
    def PB(B): return sum(v*tv**k for k,v in coef[B].items()) if B in coef else 0.0
    els=cs[ci]; W=np.zeros((8,8))
    for i,S in enumerate(els):
        for j,Sp in enumerate(els):
            acc=0.0
            for B in span:
                b1=PB(B); b2=PB(S^Sp^B)
                if b1==0 or b2==0: continue
                if (S^B) not in kern: continue
                acc+= b1*b2*tauv**popc(S^B)
            W[i,j]=acc
    return 0.5*(W+W.T)
chi=np.zeros((N,N))
for S in range(N): chi[:,S]=np.array([(-1.0)**(bin(u&S).count("1")%2) for u in range(N)])
P("")
P("%-6s %-14s %-14s %-14s %-14s %-10s"%("beta","sym top0","sym top5","sym top5/top0","true top5/top0","ratio"))
for beta in (0.3,0.5,0.7,0.9,1.2,1.5):
    W0=sym_block(0,beta); W5=sym_block(5,beta)
    s0=np.max(np.linalg.eigvalsh(W0)); s5=np.max(np.linalg.eigvalsh(W5))
    # true
    ii=np.arange(N,dtype=np.int64)
    F=np.zeros(N)
    for u0 in range(1<<ns):
        u0d=[(u0>>s)&1 for s in range(ns)]
        d=np.zeros(NL)
        for xs in sites:
            for a in range(d_s):
                y=list(xs); y[a]=(xs[a]+1)%L
                d[lid(xs,a)]+= 1.0 if u0d[idx[tuple(xs)]]==u0d[idx[tuple(y)]] else -1.0
        arr=np.ones(1)
        for ll in range(NL):
            nn=arr.size; a1=np.exp(beta*d[ll]); b1=np.exp(-beta*d[ll])
            new=np.empty(2*nn); new[:nn]=arr*a1; new[nn:]=arr*b1; arr=new
        F+=arr
    Q=np.zeros(N)
    for pl in plaq:
        tt=np.zeros(N,dtype=np.int64)
        for l in pl: tt^=((ii>>l)&1)
        Q+=1.0-2.0*tt.astype(np.float64); del tt
    Q/=len(plaq); del ii
    Mf=np.exp(-beta/2*(len(plaq)-Q*len(plaq)))
    T=Mf[:,None]*F[np.arange(N)[None,:]^np.arange(N)[:,None]]*Mf[None,:]
    T=0.5*(T+T.T); Wt=(chi@T@chi)/N; Wt=0.5*(Wt+Wt.T)
    evW=np.sort(np.linalg.eigvalsh(Wt))[::-1]
    ids=np.array(cs[5]); true5=np.max(np.linalg.eigvalsh(Wt[np.ix_(ids,ids)]))/evW[0]
    P("%-6.2f %-14.10f %-14.10f %-14.10f %-14.10f %-10.6f"%(beta,s0,s5,s5/s0,true5,(s5/s0)/true5))
    del T,Wt
OUT.close()
