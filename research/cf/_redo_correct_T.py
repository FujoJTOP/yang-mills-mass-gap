import numpy as np, io, sys, itertools
from math import comb
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_redo_correct_T.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
def wht(a):
    a=a.copy(); n=a.size; h=1
    while h<n:
        v=a.reshape(-1,2,h); t=v[:,0,:]-v[:,1,:]; v[:,0,:]+=v[:,1,:]; v[:,1,:]=t; h*=2
    return a
d_s=2; L=2; ns=L**d_s; NL=d_s*ns; N=1<<NL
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
P("dimcheck: d_s=2 L=2 -> NL=%d plaq=%d tp=%d N=%d"%(NL,len(plaq),len(tp),N))
assert NL==8 and comb(2,2)*ns==4 and len(tp)==NL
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
chi=np.zeros((N,N))
for S in range(N):
    chi[:,S]=np.array([(-1.0)**(bin(u&S).count("1")%2) for u in range(N)])
for beta in (0.5,0.9):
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
    T=Mf[:,None]*F[np.arange(N)[None,:]^np.arange(N)[:,None]]*Mf[None,:]
    T=0.5*(T+T.T)
    ev=np.sort(np.linalg.eigvalsh(T))[::-1]
    W=(chi@T@chi)/N; W=0.5*(W+W.T)
    evW=np.sort(np.linalg.eigvalsh(W))[::-1]
    P("")
    P("=== beta=%.2f (CORRECT T, kernel F) ==="%beta)
    P("   max|eig(T)-eig(W)| = %.3e"%np.max(np.abs(ev-evW)))
    off=0.0
    for i,c in enumerate(cs):
        ids=np.array(c); mask=np.ones(N,dtype=bool); mask[ids]=False
        blk=W[np.ix_(ids,np.array([j for j in range(N) if mask[j]]))]
        off=max(off,np.abs(blk).max())
    P("   max|W| outside blocks = %.3e ; max|W| = %.3e"%(off,np.abs(W).max()))
    allb=[]
    for c in cs:
        ids=np.array(c); allb.append(np.linalg.eigvalsh(W[np.ix_(ids,ids)]))
    full=np.sort(np.concatenate(allb))[::-1]
    P("   union of block spectra vs eig(W): max diff = %.3e"%np.max(np.abs(full-evW)))
    P("   top-8 of eig(W): %s"%(" ".join("%.10f"%(x/evW[0]) for x in evW[:8])))
    # phi_0
    w0,V0=np.linalg.eigh(W); o=np.argsort(w0)[::-1]; w0=w0[o]; V0=V0[:,o]
    e0=V0[:,0]
    big=[j for j in range(N) if abs(e0[j])>1e-6]
    occ=[i for i,c in enumerate(cs) if any(j in c for j in big)]
    P("   phi_0 occupies cosets: %s"%occ)
    if len(occ)==1:
        ids=np.array(cs[occ[0]])
        evb=np.sort(np.linalg.eigvalsh(W[np.ix_(ids,ids)]))[::-1]/evW[0]
        P("   that block's spectrum / lambda_0 : %s"%(" ".join("%.10f"%x for x in evb)))
    # lambda_* via q
    phi0=(chi@e0)/np.sqrt(N); phi0/=np.linalg.norm(phi0)
    Z=float((phi0*phi0).sum()); mq=float((phi0*phi0*Q).sum())/Z
    wq=Q*phi0
    a2=np.zeros(N)
    for i in range(N):
        a2[i]=(wq@(chi@V0[:,i]/np.sqrt(N)))**2
    star=int(np.argmax(a2[1:])+1)
    P("   <q>=%.10f ; lambda_*/lambda_0 = %.10f"% (mq, evW[star]/evW[0]))
    # all blocks' shapes
    shapes={}
    for i,c in enumerate(cs):
        ids=np.array(c)
        r=np.sort(np.linalg.eigvalsh(W[np.ix_(ids,ids)]))[::-1]/evW[0]
        shapes.setdefault(tuple(np.round(r/r[0],9)),[]).append(i)
    P("   #distinct block shapes = %d"%len(shapes))
    for k,v in list(shapes.items())[:6]:
        P("      %s  n=%d"%((" ".join("%.8f"%x for x in k[:4])),len(v)))
    del T,W
OUT.close()
