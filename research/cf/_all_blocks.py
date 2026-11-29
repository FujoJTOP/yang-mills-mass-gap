import numpy as np, io, sys, itertools
from math import comb
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_all_blocks.out","w",encoding="utf-8")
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
beta=0.5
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
Q/=len(plaq)
Mf=np.exp(-beta/2*(len(plaq)-Q*len(plaq)))
T=Mf[:,None]*Fh[ii[None,:]^ii[:,None]]*Mf[None,:]
T=0.5*(T+T.T)
ev,V=np.linalg.eigh(T); o=np.argsort(ev)[::-1]; ev=ev[o]; V=V[:,o]
w=Q*V[:,0]; a2=(w@V)**2
star=int(np.argmax(a2[1:])+1)
trg=ev[star]/ev[0]
P("")
P("global: top-6 = %s"%(" ".join("%.10f"%(x/ev[0]) for x in ev[:6])))
P("lambda_*/lambda_0 = %.10f (index %d)"%(trg,star))
P("")
# all 32 blocks
seen=set(); cs=[]
for s in range(N):
    if s in seen: continue
    c=sorted([s^x for x in span]); cs.append(c); seen|=set(c)
P("computing all %d blocks of size %d ..."%(len(cs),len(span)))
allr=[]
for i,c in enumerate(cs):
    ids=np.array(c)
    evb=np.linalg.eigvalsh(T[np.ix_(ids,ids)])
    allr.append(evb)
    if i<8 or i in (0,):
        P("  block %-2d (rep %-10s) top-3 ratios: %s"%(i,bin(c[0]),
            " ".join("%.10f"%(x/ev[0]) for x in np.sort(evb)[::-1][:3])))
# full spectrum from blocks
full=np.sort(np.concatenate(allr))[::-1]
P("")
P("spectrum from blocks vs global:")
P("  blocks: %s"%(" ".join("%.10f"%(x/ev[0]) for x in full[:8])))
P("  global: %s"%(" ".join("%.10f"%(x/ev[0]) for x in ev[:8])))
P("  max |diff| over first 8 = %.3e"%np.max(np.abs(full[:8]/ev[0]-ev[:8]/ev[0])))
P("  max |diff| over all     = %.3e"%np.max(np.abs(full/ev[0]-ev/ev[0])))
# which block contains lambda_* ?
P("")
for i,c in enumerate(cs):
    r=allr[i]/ev[0]
    hit=[j for j in range(len(r)) if abs(r[j]-trg)<1e-8]
    if hit:
        P("  lambda_* found in block %d (coset rep %s) at slot %s"%(i,bin(c[0]),hit))
        P("     block spectrum (global-normalized): %s"%(" ".join("%.10f"%x for x in np.sort(allr[i])[::-1])))
# also: which cosets does phi_0 occupy (WHT)
h=wht(V[:,0].copy())/np.sqrt(N)
mag=np.abs(h); big=[j for j in range(N) if mag[j]>1e-6]
P("")
occ=[i for i,c in enumerate(cs) if any(j in c for j in big)]
P("phi_0 occupies cosets: %s"%occ)
OUT.close()
