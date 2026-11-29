import numpy as np, io, sys, itertools
from math import comb
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_lambda_star_correct.out","w",encoding="utf-8")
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
seen=set(); cs=[]
for s in range(N):
    if s in seen: continue
    c=sorted([s^x for x in span]); cs.append(c); seen|=set(c)
PC=np.array([bin(i).count("1")%2 for i in range(N)])
H=np.empty((N,N))
for S in range(N):
    H[:,S]=(-1.0)**((PC & np.array([bin(S).count("1")]*1))) # placeholder
H=np.empty((N,N))
for S in range(N):
    e=np.zeros(N,dtype=np.int64); e[S]=1
    # chi_S(U) = (-1)^{popcount(U&S)}
    Us=np.arange(N,dtype=np.int64)
    H[:,S]=(-1.0)**np.array([bin(int(u)&S).count("1")%2 for u in Us])
def build(beta):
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
    Fh=wht(F)
    Q=np.zeros(N)
    for pl in plaq:
        t=np.zeros(N,dtype=np.int64)
        for l in pl: t^=((ii>>l)&1)
        Q+=1.0-2.0*t.astype(np.float64); del t
    Q/=len(plaq); del ii
    Mf=np.exp(-beta/2*(len(plaq)-Q*len(plaq)))
    return Fh,Mf,Q
for beta in (0.5,0.9):
    Fh,Mf,Q=build(beta)
    ii=np.arange(N)
    T=Mf[:,None]*Fh[ii[None,:]^ii[:,None]]*Mf[None,:]
    T=0.5*(T+T.T)
    W=(H@T@H)/N; W=0.5*(W+W.T)
    evW,evecW=np.linalg.eigh(W); o=np.argsort(evW)[::-1]; evW=evW[o]; evecW=evecW[:,o]
    # q in WHT basis is diagonal: q = (1/N_P) sum chi_{S_P} ; in WHT it is multiplication by chi -> permutation
    # Instead compute a_i in config space: a_i = (phi0*q).phi_i ; phi_i(config) = H @ e_i(WHT)/sqrt(N)
    phi0=H[:,0]*0  # placeholder
    # phi_0 in config space = H @ (evecW[:,0]) / sqrt(N)
    phi0=H@evecW[:,0]/np.sqrt(N)
    phi0/=np.linalg.norm(phi0)
    Z=float((phi0*phi0).sum()); mq=float((phi0*phi0*Q).sum())/Z
    w=Q*phi0
    a2=np.zeros(N)
    for i in range(N):
        phi_i=H@evecW[:,i]/np.sqrt(N)
        a2[i]=(w@phi_i)**2
    star=int(np.argmax(a2[1:])+1)
    P("")
    P("=== beta=%.2f : <q>=%.10f  Var=%.8e ==="%(beta,mq,float((phi0*phi0*Q*Q).sum())/Z-mq*mq))
    P("   top-6 eigenvalues of W : %s"%(" ".join("%.10f"%(x/evW[0]) for x in evW[:6])))
    P("   lambda_*/lambda_0 = %.10f at WHT index %d"%(evW[star]/evW[0],star))
    P("   which coset is WHT index %d in ?"%star)
    for i,c in enumerate(cs):
        if star in c: P("      coset %d (rep %s), size %d"%(i,bin(c[0]),len(c)))
    P("   phi_0's dominant WHT components (top-6 by |evecW[:,0]|):")
    oo=np.argsort(np.abs(evecW[:,0]))[::-1][:6]
    P("      %s"%[ (int(j), round(float(abs(evecW[j,0])),6)) for j in oo])
    occ=set()
    big=[j for j in range(N) if abs(evecW[j,0])>1e-6]
    for j in big:
        for i,c in enumerate(cs):
            if j in c: occ.add(i)
    P("   phi_0 occupies cosets: %s"%sorted(occ))
    P("   lambda_*'s coset(s): %s"%[i for i,c in enumerate(cs) if star in c])
    # block spectrum of phi_0's coset
    for i in sorted(occ):
        ids=np.array(cs[i])
        evb=np.sort(np.linalg.eigvalsh(W[np.ix_(ids,ids)]))[::-1]
        P("   coset %d block spectrum /lambda_0 : %s"%(i," ".join("%.10f"%(x/evW[0]) for x in evb)))
    del T,W
OUT.close()
