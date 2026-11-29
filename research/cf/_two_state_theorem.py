import numpy as np, io, sys, itertools
from math import comb
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_two_state_theorem.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
def wht(a):
    n=a.size; h=1
    while h<n:
        v=a.reshape(-1,2,h); t=v[:,0,:]-v[:,1,:]; v[:,0,:]+=v[:,1,:]; v[:,1,:]=t; h*=2
    return a
def run(d_s,L,beta):
    ns=L**d_s; NL=d_s*ns; N=1<<NL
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
    assert NL==d_s*L**d_s and len(plaq)==comb(d_s,2)*ns and len(tp)==NL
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
    T=Mf[:,None]*Fh[np.arange(N)[None,:]^np.arange(N)[:,None]]*Mf[None,:]
    T=0.5*(T+T.T)
    ev,V=np.linalg.eigh(T)
    o=np.argsort(ev)[::-1]; ev=ev[o]; V=V[:,o]
    p0=V[:,0]
    Z=float((p0*p0).sum()); mq=float((p0*p0*Q).sum())/Z
    w=Q*p0
    a2=(w@V)**2
    tot=a2.sum()
    P("=== d_s=%d L=%d beta=%.2f : N=%d === "%(d_s,L,beta,N))
    P("   <q>=%.12f  Var=%.10e  sum a_i^2=%.10e  <q^2>=%.10e"%(
        mq,float((p0*p0*Q*Q).sum())/Z-mq*mq,tot,float((p0*p0*Q*Q).sum())/Z))
    P("   nonzero a_i^2 (>1e-14 * max): %d of %d"%(int((a2>1e-14*a2.max()).sum()),N))
    idxs=np.argsort(a2)[::-1][:8]
    P("   top-8 |a_i|^2 and their eigenvalues:")
    for i in idxs:
        P("      i=%-4d lam/lam0=%.10f  a_i^2=%-16.6e  frac=%.6e"%(i,ev[i]/ev[0],a2[i],a2[i]/tot))
    P("   sum of top-8 frac = %.12f"%sum(a2[i]/tot for i in idxs))
    P("")
    del T,ev,V
for (d_s,L) in ((2,2),(2,3)):
    for beta in (0.5,0.9):
        run(d_s,L,beta)
P("=== reading ===")
P("  if only ~2 eigenvectors carry weight, q's correlator is a single exponential exactly.")
OUT.close()
