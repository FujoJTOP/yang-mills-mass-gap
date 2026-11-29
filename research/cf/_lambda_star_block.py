import numpy as np, io, sys, itertools
from math import comb
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_lambda_star_block.out","w",encoding="utf-8")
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
FULL=(1<<NL)-1
span2=sorted([FULL^x for x in span])
P("  span  = %s"%[bin(x) for x in span])
P("  span2 = %s"%[bin(x) for x in span2])
P("  overlap span & span2 = %s"%[bin(x) for x in sorted(set(span)&set(span2))])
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
P("")
for beta in (0.5,0.9):
    Fh,Mf,Q=build(beta)
    ii=np.arange(N)
    T=Mf[:,None]*Fh[ii[None,:]^ii[:,None]]*Mf[None,:]
    T=0.5*(T+T.T)
    ev,V=np.linalg.eigh(T); o=np.argsort(ev)[::-1]; ev=ev[o]; V=V[:,o]
    w=Q*V[:,0]; a2=(w@V)**2
    star=int(np.argmax(a2[1:])+1)
    trg=ev[star]/ev[0]
    P("=== beta=%.2f : global top-6 = %s ==="%(beta," ".join("%.8f"%(x/ev[0]) for x in ev[:6])))
    P("   lambda_*/lambda_0 = %.10f at index %d"%(trg,star))
    for nm,ids in (("span",span),("span2",span2),("span+span2",sorted(set(span)|set(span2)))):
        ids=np.array(ids)
        Tb=T[np.ix_(ids,ids)]
        evb=np.linalg.eigvalsh(Tb); evb=np.sort(evb)[::-1]
        rat=evb/evb[0]
        hit=[i for i in range(len(rat)) if abs(evb[i]/ev[0]-trg)<1e-8]
        P("   block %-10s size=%-4d top=%-14.10f  contains lambda_*? %s"%(
            nm,len(ids),evb[0]/ev[0],("yes i=%s"%hit) if hit else "no"))
    P("")
    del T
P("=== reading ===")
P("  whichever block contains lambda_* identifies the sector where q's channel lives.")
OUT.close()
