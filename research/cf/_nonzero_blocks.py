import numpy as np, io, sys, itertools
from math import comb
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_nonzero_blocks.out","w",encoding="utf-8")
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
# boundary operator -> ker d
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
for coef in itertools.product([0,1],repeat=len(basis)):
    v=np.zeros(NL,dtype=np.int64)
    for i,c in enumerate(coef):
        if c: v^=basis[i]
    kerd.add(int(sum(int(v[l])<<l for l in range(NL))))
kerd=sorted(kerd)
P("  dim ker d = %d ; |ker d| = %d"%(len(basis),len(kerd)))
P("  span size = %d ; [ker d : span] = %d"%(len(span),len(kerd)//len(span)))
seen=set(); cs=[]
for s in range(N):
    if s in seen: continue
    c=sorted([s^x for x in span]); cs.append(c); seen|=set(c)
inside=[i for i,c in enumerate(cs) if set(c)<=set(kerd)]
P("  cosets fully inside ker d : %s"%inside)
P("  their reps: %s"%[bin(cs[i][0]) for i in inside])
# numeric blocks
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
    W=(chi@T@chi)/N; W=0.5*(W+W.T)
    evW=np.sort(np.linalg.eigvalsh(W))[::-1]
    P("")
    P("=== beta=%.2f : lambda_top = %.10e ==="%(beta,evW[0]))
    tot=0
    for i in inside:
        ids=np.array(cs[i])
        evb=np.sort(np.linalg.eigvalsh(W[np.ix_(ids,ids)]))[::-1]
        P("   coset %-2d (rep %-12s) top/lambda_0 = %.10f ; full block rel: %s"%(
            i,bin(cs[i][0]),evb[0]/evW[0]," ".join("%.8f"%(x/evb[0]) for x in evb)))
        tot+= 1
    # verify: blocks outside kerd are zero
    mx=0.0
    for i,c in enumerate(cs):
        if i in inside: continue
        ids=np.array(c)
        mx=max(mx,np.abs(W[np.ix_(ids,ids)]).max())
    P("   max |W| in blocks OUTSIDE ker d = %.3e"%mx)
    P("   sum of 4 inside-block spectra vs full : max diff = %.3e"%
      np.max(np.abs(np.sort(np.concatenate([np.linalg.eigvalsh(W[np.ix_(np.array(cs[i]),np.array(cs[i]))]) for i in inside]))[::-1]-evW)))
    del T,W
OUT.close()
