import numpy as np, io, sys, itertools, time, gc
from math import comb
from scipy.sparse.linalg import LinearOperator, eigsh
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_mphys_beta_scan.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): d_s=3, L=2 -> NL=24 ; plaq=C(3,2)*8=24 ; tp=24")
d_s=3; L=2; ns=L**d_s; NL=d_s*ns; N=1<<NL
assert NL==24 and comb(3,2)*ns==24
P("EST PEAK: ~2.6 GB ; Q built once, F/Mf rebuilt per beta")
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
    for (a,b) in ((0,1),(0,2),(1,2)):
        e1=[0]*d_s; e2=[0]*d_s; e1[a]=1; e2[b]=1
        plaq.append([lid(xs,a),lid(tuple(np.add(xs,e1)),b),lid(xs,b),lid(tuple(np.add(xs,e2)),a)])
P("  NL=%d plaq=%d tp=%d ns=%d N=%d"%(NL,len(plaq),len(tp),ns,N))
def wht(a):
    n=a.size; h=1
    while h<n:
        v=a.reshape(-1,2,h); t=v[:,0,:]-v[:,1,:]; v[:,0,:]+=v[:,1,:]; v[:,1,:]=t; h*=2
    return a
ii=np.arange(N,dtype=np.int64)
Q=np.zeros(N,dtype=np.float64)
for pl in plaq:
    t=np.zeros(N,dtype=np.int64)
    for l in pl: t^=((ii>>l)&1)
    Q+=1.0-2.0*t.astype(np.float64); del t
Q/=len(plaq); del ii
P("  Q built")
def buildF(beta):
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
    return wht(F)
P("")
P("%-6s %-16s %-16s %-16s %-16s %-12s"%("beta","lam0","lam1/lam0","lam2/lam0","m_phys","[s]"))
res=[]
for beta in (0.4,0.7,1.0,1.3):
    ts=time.time()
    Fh=buildF(beta)
    Mf=np.exp(-beta/2*(len(plaq)-Q*len(plaq)))
    BUF=np.empty(N)
    def Tfull(v):
        np.multiply(Mf,v,out=BUF)
        wht(BUF); np.multiply(BUF,Fh,out=BUF); wht(BUF)
        np.multiply(BUF,1.0/N,out=BUF)
        return Mf*BUF
    A=LinearOperator((N,N),matvec=Tfull,dtype=np.float64)
    vals,_=eigsh(A,k=3,which='LA',ncv=5,tol=1e-6,maxiter=100)
    vals=np.sort(vals)[::-1]
    mp=-np.log(vals[2]/vals[0])
    res.append((beta,vals[0],vals[1]/vals[0],vals[2]/vals[0],mp))
    P("%-6.2f %-16.8e %-16.12f %-16.12f %-16.8f %-12.0f"%(beta,vals[0],vals[1]/vals[0],vals[2]/vals[0],mp,time.time()-ts))
    del Fh,Mf,BUF,A; gc.collect()
P("")
P("=== m_phys(beta) for d_s=3, L=2 ===")
for (b,l0,r1,r2,mp) in res:
    P("  beta=%.2f  m_phys=%.8f  m_phys/beta=%.6f"%(b,mp,mp/b))
P("")
P("=== reading ===")
P("  C-2 needs m_phys bounded below uniformly in beta.")
P("  if m_phys decreases with beta, that is the wrong direction (weak coupling shrinks the lattice gap).")
OUT.close()
