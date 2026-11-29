import numpy as np, io, sys, itertools
from math import comb
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_block_test_direct.out","w",encoding="utf-8")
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
P("dimcheck: d_s=2 L=2 -> NL=%d plaq=%d tp=%d ns=%d N=%d"%(NL,len(plaq),len(tp),ns,N))
def maskof(pl):
    m=0
    for l in pl: m^=(1<<l)
    return m
SP=[maskof(pl) for pl in plaq]
span={0}
for s in SP: span |= {x^s for x in list(span)}
span=sorted(span)
P("  SP = %s"%[bin(x) for x in SP])
P("  span = %s"%[bin(x) for x in span])
beta=0.5
ii=np.arange(N,dtype=np.int64)
# 1) verify q_P has single-point WHT at S_P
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
Fh=wht(F)
Q=np.zeros(N)
Qp=[]
for pl in plaq:
    t=np.zeros(N,dtype=np.int64)
    for l in pl: t^=((ii>>l)&1)
    qq=1.0-2.0*t.astype(np.float64); del t
    Qp.append(qq); Q+=qq
Q/=len(plaq)
Mf=np.exp(-beta/2*(len(plaq)-Q*len(plaq)))
P("")
P("STEP 1: q_P's WHT should be a single point at S_P")
for i,qq in enumerate(Qp):
    h=wht(qq.copy())
    nz=[j for j in range(N) if abs(h[j])>1e-9]
    P("   q_%d : nonzero WHT at %s ; S_P=%s  match=%s"%(
        i,[bin(x) for x in nz[:4]],bin(SP[i]), set(nz)=={SP[i]} or set(nz)=={SP[i],0} or len(nz)==1))
P("")
P("STEP 2: is T block-diagonal on cosets of span?")
# T's WHT action: (T v)^ = lambda_S * [m * (m*v)]... let's do it by linear algebra in WHT basis
# In config basis: T = Mf K Mf with K[U,V]=F[U xor V]
# In WHT basis: K is diagonal with Fh ; Mf is convolution by mh=wht(Mf)/N
mh=wht(Mf)/N
P("   mh support: %s"%[bin(j) for j in range(N) if abs(mh[j])>1e-12])
def applyT_wht(vh):
    # Mf * (K * (Mf * v)) in WHT: multiplication by Mf = convolution by mh
    def convm(a):
        r=np.zeros(N)
        for j in range(N):
            if abs(mh[j])>1e-14: r+= mh[j]*a[np.arange(N)^j]
        return r
    u=convm(vh)          # Mf v
    u=u*Fh               # K
    u=convm(u)           # Mf
    return u
P("")
for S in (0, span[1], span[2], SP[0]):
    vh=np.zeros(N); vh[S]=1.0
    out=applyT_wht(vh)
    nz=[j for j in range(N) if abs(out[j])>1e-10*max(abs(out.max()),1e-300)]
    coset=sorted([S^x for x in span])
    inside=all(j in coset for j in nz)
    P("   S=%-3d (coset size %d): T e_S support size=%d ; entirely inside coset? %s"%(
        S,len(coset),len(nz),inside))
    if not inside:
        P("      outside members: %s"%[bin(j) for j in nz if j not in coset][:5])
P("")
P("STEP 3: phi_0's WHT support and its cosets")
ii2=np.arange(N)
T=Mf[:,None]*Fh[ii2[None,:]^ii2[:,None]]*Mf[None,:]
T=0.5*(T+T.T)
w,V=np.linalg.eigh(T); o=np.argsort(w)[::-1]; w=w[o]; V=V[:,o]
h=wht(V[:,0].copy())/np.sqrt(N)
mag=np.abs(h)
big=[j for j in range(N) if mag[j]>1e-6]
P("   |phi0_hat| > 1e-6 at %d points: %s"%(len(big),[bin(j) for j in big]))
cosets_of=set()
for j in big:
    for c in [sorted([j^x for x in span])]:
        pass
# list distinct cosets
seen=set(); cs=[]
for s in range(N):
    if s in seen: continue
    c=tuple(sorted([s^x for x in span])); cs.append(c); seen|=set(c)
occ=[i for i,c in enumerate(cs) if any(j in c for j in big)]
P("   phi_0 occupies %d cosets: %s"%(len(occ),[ [bin(x) for x in cs[i][:3]] for i in occ]))
OUT.close()
