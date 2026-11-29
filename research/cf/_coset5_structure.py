import numpy as np, io, sys, itertools
from math import comb
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_coset5_structure.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
d_s=2; L=2; ns=L**d_s; NL=d_s*ns; N=1<<NL
sites=list(itertools.product(range(L),repeat=d_s))
idx={s:i for i,s in enumerate(sites)}
def lid(xs,a): return a*ns+idx[tuple(x%L for x in xs)]
tp=[]
for xs in sites:
    for a in range(d_s):
        y=list(xs); y[a]=(xs[a]+1)%L
        tp.append((idx[tuple(xs)],idx[tuple(y)],lid(xs,a)))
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
for cv in itertools.product([0,1],repeat=len(basis)):
    v=np.zeros(NL,dtype=np.int64)
    for i,c in enumerate(cv):
        if c: v^=basis[i]
    kerd.add(int(sum(int(v[l])<<l for l in range(NL))))
seen=set(); cs=[]
for s in range(N):
    if s in seen: continue
    c=sorted([s^x for x in span]); cs.append(c); seen|=set(c)
inside=[i for i,c in enumerate(cs) if set(c)<=set(kerd)]
chi=np.zeros((N,N))
for S in range(N): chi[:,S]=np.array([(-1.0)**(bin(u&S).count("1")%2) for u in range(N)])
P("dimcheck: d_s=2 L=2 -> NL=%d plaq=%d N=%d ; inside=%s"%(NL,len(plaq),N,inside))
def wht(a):
    a=a.copy(); n=a.size; h=1
    while h<n:
        v=a.reshape(-1,2,h); t=v[:,0,:]-v[:,1,:]; v[:,0,:]+=v[:,1,:]; v[:,1,:]=t; h*=2
    return a
P("")
P("%-6s %-40s"%("beta","coset 5 block spectrum / its own top"))
res=[]
for beta in (0.3,0.5,0.7,0.9,1.2,1.5):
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
    evW=np.sort(np.linalg.eigvalsh(W))[::-1]; lam0=evW[0]
    ids=np.array(cs[[i for i in inside if i==5][0]])
    evb=np.sort(np.linalg.eigvalsh(W[np.ix_(ids,ids)]))[::-1]
    tab=evb/evb[0]
    q=np.exp(-4*beta)
    res.append((beta,evb[0]/lam0,tab))
    P("%-6.2f %-40s  q=e^{-4b}=%.6f"%(beta," ".join("%.10f"%x for x in tab),q))
    # try: are the entries sums of powers of q ?
    P("        ratios to top, minus q^k for k=0..3: %s"%(
        " ".join("%.3e"%(x - min((q**k for k in range(5)),key=lambda z:abs(z-x))) for x in tab)))
    del T,W
P("")
P("=== top of coset5 / lam0 vs beta, and m_phys = -ln(that) ===")
for (b,t,tab) in res:
    P("  beta=%.2f  top/lam0=%.10f  m_phys=%.8f"%(b,t,-np.log(t)))
P("")
P("=== try fitting top/lam0 to a simple function of tau=tanh(b) and t=tanh(b/2) ===")
bs=np.array([x[0] for x in res]); ts=np.array([x[1] for x in res])
P("  top/lam0 : %s"%(" ".join("%.8f"%x for x in ts)))
P("  (1-t^2)  : %s"%(" ".join("%.8f"%(1-np.tanh(b/2)**2) for b in bs)))
P("  tau^4    : %s"%(" ".join("%.8f"%np.tanh(b)**4 for b in bs)))
P("  ratio to tau^4 : %s"%(" ".join("%.8f"%(x/np.tanh(b)**4) for b,x in zip(bs,ts))))
OUT.close()
