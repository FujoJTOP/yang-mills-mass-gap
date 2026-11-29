import numpy as np, io, sys, itertools
from math import comb
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_block_structure.out","w",encoding="utf-8")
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
assert len(plaq)==comb(d_s,2)*ns and len(tp)==NL
def maskof(pl):
    m=0
    for l in pl: m^=(1<<l)
    return m
SP=[maskof(pl) for pl in plaq]
# span of SP over GF(2)
span={0}
for s in SP:
    span |= {x^s for x in list(span)}
span=sorted(span)
P("  plaquette vectors: %s"%[bin(x) for x in SP])
P("  dim span = %d ; |span| = %d"%(int(np.log2(len(span))),len(span)))
P("  span = %s"%[bin(x) for x in span])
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
    Fh=wht(F)          # eigenvalues of K, indexed by S
    Q=np.zeros(N)
    for pl in plaq:
        t=np.zeros(N,dtype=np.int64)
        for l in pl: t^=((ii>>l)&1)
        Q+=1.0-2.0*t.astype(np.float64); del t
    Q/=len(plaq); del ii
    Mf=np.exp(-beta/2*(len(plaq)-Q*len(plaq)))
    mh=wht(Mf)/N       # WHT coefficients of M_f
    return Fh,mh,Mf,Q
P("")
for beta in (0.5,0.9):
    Fh,mh,Mf,Q=build(beta)
    nonz=np.abs(mh)>1e-12
    P("=== beta=%.2f : M_f WHT has %d nonzero coefficients out of %d ==="%(beta,int(nonz.sum()),N))
    P("   support of mh: %s"%[bin(int(i)) for i in range(N) if nonz[i]][:20])
    P("   all in span? %s"%all(int(i) in span for i in range(N) if nonz[i]))
    # full T for reference
    ii=np.arange(N)
    T=Mf[:,None]*Fh[ii[None,:]^ii[:,None]]*Mf[None,:]
    T=0.5*(T+T.T)
    ev=np.linalg.eigvalsh(T); ev=np.sort(ev)[::-1]
    # blocks: coset reps of span
    seen=set(); cosets=[]
    for s in range(N):
        if s in seen: continue
        c=sorted([s^x for x in span])
        cosets.append(c); seen|=set(c)
    P("   #cosets = %d , each of size %d"%(len(cosets),len(span)))
    # which cosets does phi_0 occupy ? use top eigenvector
    w,V=np.linalg.eigh(T); o=np.argsort(w)[::-1]; w=w[o]; V=V[:,o]
    p0=V[:,0]
    h=wht(p0.copy())/np.sqrt(N)
    occ=[i for i in range(len(cosets)) if np.abs(h[cosets[i]]).max()>1e-8]
    P("   phi_0 occupies cosets: %s"%[cosets[i][:3] for i in occ])
    # top eigenvalues from the union of occupied cosets
    sub=sorted(set().union(*[set(cosets[i]) for i in occ]))
    P("   union size = %d"%len(sub))
    idx_sub=np.array(sub)
    Tsub=T[np.ix_(idx_sub,idx_sub)]
    evs=np.linalg.eigvalsh(Tsub); evs=np.sort(evs)[::-1]
    P("   top-6 from the subspace: %s"%" ".join("%.10f"%(x/evs[0]) for x in evs[:6]))
    P("   top-6 from the full matrix: %s"%" ".join("%.10f"%(x/ev[0]) for x in ev[:6]))
    P("   max |diff| of ratios = %.3e"%np.max(np.abs(evs[:6]/evs[0]-ev[:6]/ev[0])))
    P("")
    del T
P("=== reading ===")
P("  if the subspace block reproduces the full top spectrum, the block structure is exact.")
OUT.close()
