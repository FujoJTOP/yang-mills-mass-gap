import numpy as np, io, sys, itertools
from math import comb
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_8x8_closed_form.out","w",encoding="utf-8")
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
    mh=wht(Mf)/N
    return Fh,mh,Mf,Q
for beta in (0.5,0.9):
    Fh,mh,Mf,Q=build(beta)
    ii=np.arange(N)
    T=Mf[:,None]*Fh[ii[None,:]^ii[:,None]]*Mf[None,:]
    T=0.5*(T+T.T)
    # reference: brute force W
    PC=np.array([bin(i).count("1")%2 for i in range(N)])
    Hmat=np.zeros((N,N))
    for S in range(N):
        Hmat[:,S]=np.array([(-1.0)**(bin(u&S).count("1")%2) for u in range(N)])
    Wref=(Hmat@T@Hmat)/N; Wref=0.5*(Wref+Wref.T)
    # closed form
    Wcf=np.zeros((N,N))
    Bs=[B for B in span if abs(mh[B])>1e-14]
    P("")
    P("=== beta=%.2f : #nonzero mh = %d (all in span) ==="%(beta,len([B for B in range(N) if abs(mh[B])>1e-14])))
    for S in range(N):
        for Sp in range(N):
            v=0.0
            for B in range(N):
                if abs(mh[B])<1e-14: continue
                v+= mh[B]*mh[S^Sp^B]*Fh[S^B]
            Wcf[S,Sp]=v
    Wcf=0.5*(Wcf+Wcf.T)
    P("   max |Wcf - Wref| = %.3e ; max|Wref| = %.3e"%(np.max(np.abs(Wcf-Wref)),np.abs(Wref).max()))
    # block 0 (coset of 0)
    ids=np.array(cs[0])
    evb=np.sort(np.linalg.eigvalsh(Wref[np.ix_(ids,ids)]))[::-1]
    evcf=np.sort(np.linalg.eigvalsh(Wcf[np.ix_(ids,ids)]))[::-1]
    P("   block 0 spectrum: %s"%(" ".join("%.10f"%(x/evb[0]) for x in evb)))
    P("   from closed form : %s"%(" ".join("%.10f"%(x/evcf[0]) for x in evcf)))
    P("   max |diff| = %.3e"%np.max(np.abs(evb-evcf)))
    # show the 8x8 matrix entries in closed form
    P("   8x8 block matrix (coset 0, entries normalized by diag[0,0]):")
    M8=Wcf[np.ix_(ids,ids)]
    P("      "+"\n      ".join(" ".join("%9.5f"%(M8[i,j]/M8[0,0]) for j in range(8)) for i in range(8)))
    del T,Wref
OUT.close()
