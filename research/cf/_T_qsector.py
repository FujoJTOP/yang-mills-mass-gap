import numpy as np, io, sys, itertools
from math import comb
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_T_qsector.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
d_s=2; L=2; ns=L**d_s; NL=d_s*ns
assert NL==8 and comb(d_s,2)*ns==4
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
N=1<<NL
P("dimcheck: d_s=%d L=%d -> NL=%d plaq=%d tp=%d ns=%d N=%d"%(d_s,L,NL,len(plaq),len(tp),ns,N))
assert len(plaq)==comb(d_s,2)*ns and len(tp)==NL
ii=np.arange(N,dtype=np.int64)
Q=np.zeros(N)
for pl in plaq:
    t=np.zeros(N,dtype=np.int64)
    for l in pl: t^=((ii>>l)&1)
    Q+=1.0-2.0*t.astype(np.float64); del t
Q/=len(plaq)
D=np.zeros((1<<ns,NL))
for u0 in range(1<<ns):
    u0d=[(u0>>s)&1 for s in range(ns)]
    for (s1,s2,ll) in tp: D[u0,ll]+= 1.0 if u0d[s1]==u0d[s2] else -1.0
XOR=ii[None,:]^ii[:,None]
P("")
for beta in (0.3,0.7,1.2,2.0):
    COSH=np.cosh(beta*D); SINH=np.sinh(beta*D)
    Fv=np.empty(N)
    for m in range(N):
        tot=np.ones(1<<ns)
        for l in range(NL): tot=tot*(SINH[:,l] if ((m>>l)&1) else COSH[:,l])
        Fv[m]=float(tot.sum())
    Mf=np.exp(-beta/2*(len(plaq)-Q*len(plaq)))
    T=Mf[:,None]*Fv[XOR]*Mf[None,:]
    T=0.5*(T+T.T)
    ev,V=np.linalg.eigh(T)
    o=np.argsort(ev)[::-1]; ev=ev[o]; V=V[:,o]
    p0=V[:,0]; p2=p0*p0
    mq0=float((p2*Q).sum())
    w=np.empty(N)
    for i in range(N):
        a=float(p2@(p0*Q*V[:,i])) if False else float((p2*Q*V[:,i]).sum())
        b=float((p2*V[:,i]).sum())
        w[i]=(a-mq0*b)**2
    wmax=w.max()
    wn=w/wmax if wmax>0 else w
    idxs=[i for i in range(1,N) if wn[i]>1e-10]
    first=idxs[0] if idxs else -1
    P("beta=%.2f  lam0=%.10e  lam1/lam0=%.12f"%(beta,ev[0],ev[1]/ev[0]))
    P("   top-8 ev ratios : "+" ".join("%.10f"%(x/ev[0]) for x in ev[:8]))
    P("   top-8 q weights : "+" ".join("%.2e"%x for x in wn[:8]))
    if first>0:
        P("   first q-coupled index = %d ; lam/lam0 = %.10e ; m_q = %.6f"%(
            first,ev[first]/ev[0],-np.log(ev[first]/ev[0])))
    else:
        P("   no q-coupled index with w>1e-10")
    P("   Var(Q) on phi_0 = %.10e"%float((p2*Q*Q).sum()-mq0*mq0))
    P("")
    del T,ev,V
P("=== reading ===")
P("  m_q = -ln(lambda_first/lam0) with 'first' the first eigenvector carrying q weight.")
P("  that is the C-2 quantity: the exponential rate in the q (plaquette) sector.")
OUT.close()
