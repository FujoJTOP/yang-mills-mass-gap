import numpy as np, io, sys, itertools
from math import comb
from scipy.sparse.linalg import LinearOperator, eigsh
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_qrate_corrected.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
def wht(a):
    a=a.copy(); n=a.size; h=1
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
    Fh=wht(F); del F
    Q=np.zeros(N)
    for pl in plaq:
        t=np.zeros(N,dtype=np.int64)
        for l in pl: t^=((ii>>l)&1)
        Q+=1.0-2.0*t.astype(np.float64); del t
    Q/=len(plaq)
    Mf=np.exp(-beta/2*(len(plaq)-Q*len(plaq)))
    return Fh,Mf,Q,N,NL,ns,len(plaq)
P("CORRECTED spectral weight: a_i = (phi_0 * q) . phi_i   (one power of phi_0, not two)")
P("  <q_0 q_t> = (1/Z) sum_i lambda_i^t a_i^2 ,  Z = sum_x phi_0(x)^2")
P("")
for L in (2,3):
    ns,NL,N=0,0,0
    for beta in (0.7,):
        Fh,Mf,Q,N,NL,ns,npl=build(2,L,beta)
        P("=== d_s=2 L=%d : NL=%d N=%d plaq=%d beta=%.2f ==="%(L,NL,N,npl,beta))
        def Tfull(v):
            z=wht(Mf*v); z*=Fh; z=wht(z); z*=1.0/N
            return Mf*z
        A=LinearOperator((N,N),matvec=Tfull,dtype=np.float64)
        kk=10
        vals,vecs=eigsh(A,k=kk,which='LA',ncv=min(3*kk+10,60),tol=1e-12,maxiter=1500)
        o=np.argsort(vals)[::-1]; vals=vals[o]; vecs=vecs[:,o]
        P("  top-%d ev ratios: %s"%(kk," ".join("%.10f"%(x/vals[0]) for x in vals)))
        p0=vecs[:,0]; p0=p0/np.linalg.norm(p0)
        Z=float((p0*p0).sum())
        mq=float((p0*p0*Q).sum())/Z
        P("  <q> = %.12f   Var(q) = %.10e"%(mq,float((p0*p0*Q*Q).sum())/Z-mq*mq))
        w=Q*p0
        P("  a_i = (phi0*q).phi_i  for i=0..%d :"%(kk-1))
        for i in range(kk):
            ai=float(w@vecs[:,i])
            P("     i=%-3d lam/lam0=%.10f   a_i=%-16.6e   a_i^2=%-16.6e"%(i,vals[i]/vals[0],ai,ai*ai))
        del A,vecs,Fh,Mf,Q
    P("")
P("=== reading ===")
P("  the q-sector gap is at the first i>=1 with a_i^2 not ~0.")
P("  compare L=2 vs L=3 to see the L-dependence.")
OUT.close()
