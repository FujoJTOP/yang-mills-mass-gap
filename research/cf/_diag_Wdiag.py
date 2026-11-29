import numpy as np, io, sys, itertools
from math import comb
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_diag_Wdiag.out","w",encoding="utf-8")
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
P("EST PEAK: ~0.9 GB")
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
U_=np.arange(N,dtype=np.int64)
def chi(S):
    # (-1)^{popcount(S & U)} for all U
    return 1.0-2.0*((np.bitwise_and(U_,S)).astype(np.int64) % 2 != 0).astype(np.float64)
# exact W_{S,S} = (1/N) sum_W F[W] * autocorr(g_S)(W),  g_S = Mf*chi_S
def Wdiag_exact(S):
    g=Mf*chi(S)
    gh=wht(g.copy())
    ac=wht(gh*gh)/N          # autocorr: sum_V g(V) g(V xor W)
    return float(np.dot(Fh,ac))/N
tau=np.tanh(beta)
def Wdiag_formula(S):
    # sum_U Fhat(U) mhat(S^U)^2  ; Fhat=wht(F)=Fh, mhat as is
    acc=0.0
    for B in spanlist:
        acc+= mh[B]*mh[B]*float(Fh[S^B])
    return acc
P("")
P("=== W_{S,S} : exact vs closed formula (S in span) ===")
P("%-16s %-24s %-24s %-12s"%("S","exact","formula","ratio"))
tests=[spanlist[0],spanlist[1],spanlist[2],spanlist[5],spanlist[17]]
for S in tests:
    e=Wdiag_exact(S); f=Wdiag_formula(S)
    P("%-16s %-24.10e %-24.10e %-12.10f"%(bin(S),e,f,f/e if e!=0 else float('nan')))
P("")
P("=== same but for S in a NON-zero coset (coset of a non-span element of ker d) ===")
# find ker d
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
spanset=set(spanlist)
outside=[x for x in sorted(kern) if x not in spanset]
P("  #ker d=%d ; #outside span=%d ; first: %s"%(len(kern),len(outside),bin(outside[0])))
for S in outside[:3]:
    e=Wdiag_exact(S); f=Wdiag_formula(S)
    P("%-16s %-24.10e %-24.10e %-12.10f"%(bin(S),e,f,f/e if e!=0 else float('nan')))
OUT.close()
