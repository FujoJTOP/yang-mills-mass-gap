import numpy as np, io, sys, itertools
from math import comb
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_diag_L3.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
def wht(a):
    n=a.size; h=1
    while h<n:
        v=a.reshape(-1,2,h); t=v[:,0,:]-v[:,1,:]; v[:,0,:]+=v[:,1,:]; v[:,1,:]=t; h*=2
    return a
d_s=2; L=3; ns=L**d_s; NL=d_s*ns; N=1<<NL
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
    for (a,b) in itertools.combinations(range(d_s),2):
        e1=[0]*d_s; e2=[0]*d_s; e1[a]=1; e2[b]=1
        plaq.append([lid(xs,a),lid(tuple(np.add(xs,e1)),b),lid(xs,b),lid(tuple(np.add(xs,e2)),a)])
assert NL==d_s*L**d_s and len(plaq)==comb(d_s,2)*L**d_s and len(tp)==NL
P("dimcheck: d_s=%d L=%d -> NL=%d plaq=%d tp=%d N=%d"%(d_s,L,NL,len(plaq),len(tp),N))
P("EST PEAK: ~0.8 GB")
beta=0.5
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
Fh=wht(F); del F
Q=np.zeros(N)
for pl in plaq:
    t=np.zeros(N,dtype=np.int64)
    for l in pl: t^=((ii>>l)&1)
    Q+=1.0-2.0*t.astype(np.float64); del t
Q/=len(plaq); del ii
Mf=np.exp(-beta/2*(len(plaq)-Q*len(plaq)))
mh=wht(Mf)/N
P("")
P("=== 1) support of mhat ===")
nzm=np.abs(mh)>1e-12
P("  #nonzero mhat = %d ; 2^plaq = %d ; |span| = %d"%(int(nzm.sum()),2**len(plaq),256))
nzidx=[i for i in range(N) if nzm[i]]
P("  first few nonzero masks: %s"%[bin(x) for x in nzidx[:8]])
P("")
P("=== 2) is mhat supported on span(plaquette vectors)? ===")
def reduce_basis(vecs):
    piv={}
    for v in vecs:
        x=v
        for p in sorted(piv,reverse=True):
            if (x>>p)&1: x^=piv[p]
        if x: piv[x.bit_length()-1]=x
    return [piv[k] for k in sorted(piv,reverse=True)]
def msum(pl):
    m=0
    for l in pl: m^=(1<<l)
    return m
SP=[msum(pl) for pl in plaq]
sb=reduce_basis(SP); M=len(sb); MS=1<<M
spanlist=[0]*MS
for j in range(1,MS):
    lb=j&-j; spanlist[j]=spanlist[j^lb]^sb[lb.bit_length()-1]
spanset=set(spanlist)
P("  dim span=%d |span|=%d"%(M,MS))
out=[i for i in nzidx if i not in spanset]
P("  #nonzero mhat OUTSIDE span = %d ; max |mhat| there = %.3e"%(
    len(out), max((abs(mh[i]) for i in out),default=0.0)))
P("")
P("=== 3) is Fhat(U) = Fhat(0) * tau^{|U|} on ker d ? ===")
A=np.zeros((ns,NL),dtype=np.int64)
for v,xs in enumerate(sites):
    for a in range(d_s):
        A[v,lid(xs,a)]^=1
        z=list(xs); z[a]=(xs[a]-1)%L
        A[v,lid(z,a)]^=1
Mw=A.copy()%2; piv=[]; r=0
for c in range(NL):
    p=None
    for i in range(r,ns):
        if Mw[i,c]==1: p=i; break
    if p is None: continue
    Mw[[r,p]]=Mw[[p,r]]
    for i in range(ns):
        if i!=r and Mw[i,c]==1: Mw[i]=(Mw[i]+Mw[r])%2
    piv.append(c); r+=1
free=[c for c in range(NL) if c not in piv]
kb=[]
for fc in free:
    v=np.zeros(NL,dtype=np.int64); v[fc]=1
    for i,pc in enumerate(piv):
        if Mw[i,fc]==1: v[pc]^=1
    kb.append(int(sum(int(v[l])<<l for l in range(NL))))
kern=set()
for cv in itertools.product([0,1],repeat=len(kb)):
    v=0
    for i,c in enumerate(cv):
        if c: v^=kb[i]
    kern.add(v)
P("  dim ker d=%d |ker d|=%d"%(len(kb),len(kern)))
tau=np.tanh(beta)
bypop={}
for U in sorted(kern):
    bypop.setdefault(bin(U).count("1"),[]).append(U)
P("  %-6s %-8s %-20s %-20s %-14s"%("|U|","count","Fhat(U)/Fhat(0)","tau^|U|","max reldev"))
worst=0.0
for k in sorted(bypop):
    Us=bypop[k][:400]
    vals=np.array([Fh[U]/Fh[0] for U in Us])
    pred=tau**k
    dev=np.max(np.abs(vals-pred))/abs(pred) if pred!=0 else np.nan
    worst=max(worst,dev)
    P("  %-6d %-8d %-20.12f %-20.12f %-14.3e"%(k,len(bypop[k]),vals[0],pred,dev))
P("")
P("  => Fhat formula holds? %s (worst reldev %.3e)"%("YES" if worst<1e-9 else "NO",worst))
P("")
P("=== 4) check Fhat=0 for U NOT in ker d ===")
notk=[i for i in nzidx if i not in kern]
P("  #nonzero Fhat outside ker d = %d ; max = %.3e"%(len(notk),max((abs(Fh[i]) for i in notk),default=0.0)))
OUT.close()
