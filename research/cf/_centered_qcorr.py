import numpy as np, io, sys, itertools, time
from math import comb
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_centered_qcorr.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
def wht(a):
    n=a.size; h=1
    while h<n:
        v=a.reshape(-1,2,h); t=v[:,0,:]-v[:,1,:]; v[:,0,:]+=v[:,1,:]; v[:,1,:]=t; h*=2
    return a
def run(d_s,L,beta,TPOW,NPOW):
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
    P("=== d_s=%d L=%d beta=%.2f : NL=%d plaq=%d tp=%d ns=%d N=%d ==="%(d_s,L,beta,NL,len(plaq),len(tp),ns,N))
    ii=np.arange(N,dtype=np.int64)
    F=np.zeros(N,dtype=np.float64)
    for u0 in range(1<<ns):
        u0d=[(u0>>s)&1 for s in range(ns)]
        d=np.zeros(NL)
        for (s1,s2,ll) in tp: d[ll]+= 1.0 if u0d[s1]==u0d[s2] else -1.0
        arr=np.ones(1)
        for ll in range(NL):
            nn=arr.size; a=np.exp(beta*d[ll]); b=np.exp(-beta*d[ll])
            new=np.empty(2*nn); new[:nn]=arr*a; new[nn:]=arr*b; arr=new
        F+=arr
    Fh=wht(F); del F
    Q=np.zeros(N,dtype=np.float64)
    for pl in plaq:
        t=np.zeros(N,dtype=np.int64)
        for l in pl: t^=((ii>>l)&1)
        Q+=1.0-2.0*t.astype(np.float64); del t
    Q/=len(plaq); del ii
    Mf=np.exp(-beta/2*(len(plaq)-Q*len(plaq)))
    buf=np.empty(N)
    def Tfull(v):
        np.multiply(Mf,v,out=buf)
        wht(buf); np.multiply(buf,Fh,out=buf); wht(buf)
        np.multiply(buf,1.0/N,out=buf)
        return Mf*buf
    v=np.ones(N)
    for _ in range(NPOW):
        w=Tfull(v); v=w/np.linalg.norm(w)
    lam0=float(v@Tfull(v))/float(v@v)
    phi0=v; Z=float((phi0*phi0).sum())
    mq=float((phi0*phi0*Q).sum())/Z
    var=float((phi0*phi0*Q*Q).sum())/Z-mq*mq
    P("  lambda_0=%.10e  <q>=%.12f  Var(q)=%.10e  Z=%.6e"%(lam0,mq,var,Z))
    base=(Q-mq)*phi0
    u=base.copy()
    vals=[]
    for t in range(TPOW+1):
        vals.append(float(base@u)/Z)
        u=Tfull(u)/lam0
    vals=np.array(vals)
    P("  centered correlator c~(t)/c~(0):")
    for t in range(TPOW+1):
        P("     t=%-2d  c~=%-20.10e   ratio=%-16.10e"%(t,vals[t],vals[t]/vals[0]))
    P("  local rates -ln(c~(t)/c~(t-1)):")
    rs=[]
    for t in range(1,TPOW+1):
        if vals[t]>0 and vals[t-1]>0:
            r=-np.log(vals[t]/vals[t-1]); rs.append((t,r))
            P("     t=%-2d  %.8f"%(t,r))
    if rs:
        P("  => m_q estimate (last 3): %s"%(" ".join("%.6f"%r for (_,r) in rs[-3:])))
    P("")
    del Fh,Mf,Q,buf,phi0,base,u
for (d_s,L,beta,TP,NP) in ((2,2,0.7,14,50),(2,3,0.7,14,50),(3,2,0.7,12,60)):
    run(d_s,L,beta,TP,NP)
P("=== reading ===")
P("  centering removes the <q>^2 cancellation, so c~(t) is resolvable far below 1e-14.")
OUT.close()
