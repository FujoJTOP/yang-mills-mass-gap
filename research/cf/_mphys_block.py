import numpy as np, io, sys, itertools
from math import comb
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_mphys_block.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
def wht(a):
    a=a.copy(); n=a.size; h=1
    while h<n:
        v=a.reshape(-1,2,h); t=v[:,0,:]-v[:,1,:]; v[:,0,:]+=v[:,1,:]; v[:,1,:]=t; h*=2
    return a
d_s=2; L=2; ns=L**d_s; NL=d_s*ns; N=1<<NL
assert NL==8 and comb(2,2)*ns==4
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
P("dimcheck: d_s=2 L=2 -> NL=%d plaq=%d tp=%d N=%d"%(NL,len(plaq),len(tp),N))
assert len(plaq)==comb(d_s,2)*ns and len(tp)==NL
def maskof(pl):
    m=0
    for l in pl: m^=(1<<l)
    return m
SP=[maskof(pl) for pl in plaq]
span={0}
for s in SP: span |= {x^s for x in list(span)}
span=sorted(span)
seen=set(); cs=[]
for s in range(N):
    if s in seen: continue
    c=sorted([s^x for x in span]); cs.append(c); seen|=set(c)
chi=np.zeros((N,N))
for S in range(N): chi[:,S]=np.array([(-1.0)**(bin(u&S).count("1")%2) for u in range(N)])
for beta in (0.5,0.7,0.9):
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
    ev=np.sort(np.linalg.eigvalsh(T))[::-1]
    W=(chi@T@chi)/N; W=0.5*(W+W.T)
    evW=np.sort(np.linalg.eigvalsh(W))[::-1]
    # degeneracy at top
    r=evW/evW[0]
    deg=sum(1 for x in r if x>1-1e-9)
    idx1=deg        # first non-degenerate
    mp=-np.log(r[idx1])
    P("")
    P("=== beta=%.2f : top degeneracy = %d ; lambda_1/lambda_0 = %.10f ; m_phys = %.8f ==="%(
        beta,deg,r[idx1],mp))
    # which coset block contains lambda_1 ?
    for i,c in enumerate(cs):
        ids=np.array(c)
        evb=np.linalg.eigvalsh(W[np.ix_(ids,ids)])
        if np.min(np.abs(evb-evW[idx1]))<1e-9*evW[0]:
            P("   lambda_1 is in coset block %d (rep %s)"%(i,bin(c[0])))
            P("   that block's spectrum / lambda_0 : %s"%(
                " ".join("%.10f"%(x/evW[0]) for x in np.sort(evb)[::-1])))
    # also: which coset does phi_0 (top) live in
    w0,V0=np.linalg.eigh(W); o=np.argsort(w0)[::-1]; w0=w0[o]; V0=V0[:,o]
    e0=V0[:,0]
    big=[j for j in range(N) if abs(e0[j])>1e-6]
    occ=[i for i,c in enumerate(cs) if any(j in c for j in big)]
    P("   phi_0 cosets: %s"%occ)
    del T,W
OUT.close()
