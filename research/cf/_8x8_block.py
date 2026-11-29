import numpy as np, io, sys, itertools
from math import comb
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_8x8_block.out","w",encoding="utf-8")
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
P("  span (coset of 0) = %s"%[bin(x) for x in span])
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
    mh=wht(Mf)/N
    return Fh,mh,Mf,Q
P("")
for beta in (0.5,0.9):
    Fh,mh,Mf,Q=build(beta)
    ii=np.arange(N)
    T=Mf[:,None]*Fh[ii[None,:]^ii[:,None]]*Mf[None,:]
    T=0.5*(T+T.T)
    ev,V=np.linalg.eigh(T); o=np.argsort(ev)[::-1]; ev=ev[o]; V=V[:,o]
    w=Q*V[:,0]
    a2=(w@V)**2
    star=int(np.argmax(a2[1:])+1)
    P("=== beta=%.2f : full spectrum top = %s ==="%(beta," ".join("%.8f"%(x/ev[0]) for x in ev[:5])))
    P("   lambda_*/lambda_0 (full) = %.10f  at index %d"%(ev[star]/ev[0],star))
    # 8x8 block on span
    ids=np.array(span)
    Tb=T[np.ix_(ids,ids)]
    evb=np.linalg.eigvalsh(Tb); evb=np.sort(evb)[::-1]
    P("   8x8 block top = %s"%(" ".join("%.8f"%(x/evb[0]) for x in evb)))
    # is lambda_* in the block?
    ratios_b=evb/evb[0]
    hit=[i for i in range(len(ratios_b)) if abs(ratios_b[i]-ev[star]/ev[0])<1e-8]
    P("   does %.10f appear in the block? %s"%(ev[star]/ev[0],("yes at %s"%hit) if hit else "NO"))
    # also check: is lambda_0 in the block?
    P("   is lambda_0 in the block? %s"%("yes" if abs(ratios_b[0]-1)<1e-8 else "no (block's top is %.10f of lambda_0)"%(evb[0]/ev[0])))
    P("")
    del T
P("=== reading ===")
P("  if lambda_* appears in the 8x8 block and lambda_0 does not, then q's channel is a single block")
P("  and lambda_* is the block's TOP eigenvalue (relative to the global lambda_0).")
OUT.close()
