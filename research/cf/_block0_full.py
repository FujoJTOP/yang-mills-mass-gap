import numpy as np, io, sys, itertools
from math import comb
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_block0_full.out","w",encoding="utf-8")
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
    ev,V=np.linalg.eigh(T); o=np.argsort(ev)[::-1]; ev=ev[o]; V=V[:,o]
    w=Q*V[:,0]; a2=(w@V)**2
    star=int(np.argmax(a2[1:])+1)
    trg_abs=ev[star]          # absolute, WHT-basis scale
    P("")
    P("=== beta=%.2f : lambda_* (absolute in this T) = %.10e ; global lambda_0 = %.10e ; ratio = %.10f"%(
        beta,trg_abs,ev[0],trg_abs/ev[0]))
    # class tops
    cls={}
    for i,c in enumerate(cs):
        ids=np.array(c)
        evb=np.sort(np.linalg.eigvalsh(T[np.ix_(ids,ids)]))[::-1]
        key=tuple(np.round(evb/evb[0],10))
        cls.setdefault(key,[]).append(i)
    P("   #distinct block shapes = %d"%len(cls))
    P("   distinct shapes (top-3 ratios, #blocks):")
    for k,v in cls.items():
        # absolute top of a representative
        i0=v[0]; ids=np.array(cs[i0])
        top=np.max(np.linalg.eigvalsh(T[np.ix_(ids,ids)]))
        P("      %s   n=%d   abs_top=%.10e   cosets=%s"%((" ".join("%.8f"%x for x in k[:3])),len(v),top,v))
    P("")
    P("   which coset contains lambda_* ?")
    for i,c in enumerate(cs):
        ids=np.array(c)
        evb=np.linalg.eigvalsh(T[np.ix_(ids,ids)])
        if np.min(np.abs(evb-trg_abs))<1e-10*abs(trg_abs)+1e-14:
            P("      block %d (coset %s) : FULL spectrum = %s"%(
                i,bin(c[0])," ".join("%.10e"%x for x in np.sort(evb)[::-1])))
    P("   phi_0's cosets:")
    h=wht(V[:,0].copy())/np.sqrt(N); mag=np.abs(h)
    big=[j for j in range(N) if mag[j]>1e-6]
    occ=[i for i,c in enumerate(cs) if any(j in c for j in big)]
    P("      %s  (reps %s)"%(occ,[bin(cs[i][0]) for i in occ]))
    del T,ev,V
OUT.close()
