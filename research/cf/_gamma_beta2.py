import numpy as np, io, sys, itertools
from math import comb
from scipy.sparse.linalg import LinearOperator, eigsh
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_gamma_beta2.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
def wht(a):
    n=a.size; h=1
    while h<n:
        v=a.reshape(-1,2,h); t=v[:,0,:]-v[:,1,:]; v[:,0,:]+=v[:,1,:]; v[:,1,:]=t; h*=2
    return a
def build(d_s,L,beta):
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
    return Fh,Mf,N
P("dimcheck: d_s=2 ; L=2 -> NL=8,N=256 ; L=3 -> NL=18,N=262144")
P("  eigsh(k=6, ncv=20) with explicit degeneracy detection")
P("")
def spec(d_s,L,beta):
    Fh,Mf,N=build(d_s,L,beta)
    BUF=np.empty(N)
    def Tfull(v):
        np.multiply(Mf,v,out=BUF)
        wht(BUF); np.multiply(BUF,Fh,out=BUF); wht(BUF)
        np.multiply(BUF,1.0/N,out=BUF)
        return Mf*BUF
    A=LinearOperator((N,N),matvec=Tfull,dtype=np.float64)
    vals=eigsh(A,k=6,which='LA',ncv=20,tol=1e-10,maxiter=800,return_eigenvectors=False)
    return np.sort(vals)[::-1]
P("%-6s %-22s %-22s %-12s"%("beta","m_phys(L=2)","m_phys(L=3)","gamma"))
gam=[]
for beta in (0.3,0.5,0.7,0.9,1.1,1.3):
    out={}
    for L in (2,3):
        ev=spec(2,L,beta)
        r=ev/ev[0]
        # first non-degenerate
        idx=None
        for i in range(1,len(r)):
            if r[i] < 1-1e-9: idx=i; break
        mp = -np.log(r[idx]) if idx is not None else float('nan')
        out[L]=(mp,r[:6],idx)
    g=np.log(out[2][0]/out[3][0])/np.log(1.5) if out[2][0]>0 and out[3][0]>0 else float('nan')
    gam.append((beta,g))
    P("%-6.2f %-22.10f %-22.10f %-12.6f"%(beta,out[2][0],out[3][0],g))
    P("        L=2 ratios: %s  -> first nondeg idx=%d"%(" ".join("%.8f"%x for x in out[2][1]),out[2][2]))
    P("        L=3 ratios: %s  -> first nondeg idx=%d"%(" ".join("%.8f"%x for x in out[3][1]),out[3][2]))
P("")
P("=== gamma(beta) ===")
for (b,g) in gam: P("  beta=%.2f  gamma=%.6f"%(b,g))
gs=[g for (_,g) in gam if not np.isnan(g)]
if gs: P("  mean=%.6f  min=%.6f  max=%.6f"%(np.mean(gs),min(gs),max(gs)))
OUT.close()
