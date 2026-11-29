import numpy as np, io, sys, itertools
from math import comb
import sympy as sp
from collections import defaultdict
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_psi_roots_num.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
d_s=2; L=2; ns=L**d_s; NL=d_s*ns; N=1<<NL
sites=list(itertools.product(range(L),repeat=d_s))
idx={s:i for i,s in enumerate(sites)}
def lid(xs,a): return a*ns+idx[tuple(x%L for x in xs)]
plaq=[]
for xs in sites:
    e1=(1,0); e2=(0,1)
    plaq.append([lid(xs,0),lid(tuple(np.add(xs,e1)),1),lid(xs,1),lid(tuple(np.add(xs,e2)),0)])
assert NL==8 and comb(2,2)*ns==4
def maskof(pl):
    m=0
    for l in pl: m^=(1<<l)
    return m
SP=[maskof(pl) for pl in plaq]
span={0}
for s in SP: span |= {x^s for x in list(span)}
span=sorted(span)
def popc(x): return bin(x).count("1")
nP=len(plaq)
coef=defaultdict(lambda: defaultdict(int))
for r in range(nP+1):
    for A in itertools.combinations(range(nP),r):
        B=0
        for p in A: B^=SP[p]
        coef[B][r]+=1
P("dimcheck: d_s=2 L=2 -> NL=%d plaq=%d N=%d"%(NL,len(plaq),N))
def buildW(beta):
    t=np.tanh(beta/2); tau=np.tanh(beta)
    def PB(B): return sum(v*t**k for k,v in coef[B].items()) if B in coef else 0.0
    W=np.zeros((8,8))
    for i,S in enumerate(span):
        for j,Sp in enumerate(span):
            acc=0.0
            for B in span:
                b1=PB(B); b2=PB(S^Sp^B)
                if b1==0 or b2==0: continue
                acc+= b1*b2*tau**popc(S^B)
            W[i,j]=acc
    return 0.5*(W+W.T)
P("")
P("%-7s %-16s %-16s %-16s %-16s %-16s %-10s"%("beta","lam_top","psi_r1/ltop","psi_r2/ltop","psi_r3/ltop","psi_r4/ltop","m_q"))
P("")
mq=[]
for beta in (0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9,1.0,1.2,1.5):
    W=buildW(beta)
    ev=np.sort(np.linalg.eigvalsh(W))[::-1]
    lamtop=ev[0]
    x0=np.tanh(beta)**4*(1-np.tanh(beta/2)**2)**4
    # the 4-fold eigenvalues are all ~x0 ; the other 4 are the Psi roots
    mask=np.array([abs(e-x0)>1e-10*lamtop for e in ev])
    psi=ev[mask]
    psi=np.sort(psi)[::-1]
    m=-np.log(psi[0]/lamtop) if len(psi)>0 and psi[0]>0 else float('nan')
    mq.append((beta,lamtop,x0/lamtop,psi,m))
    P("%-7.2f %-16.8e %s %-10.6f"%(beta,lamtop,
        " ".join("%-16.10f"%(p/lamtop) for p in (list(psi)+[0]*4)[:4]), m))
P("")
P("=== m_q(beta) ===")
for (b,lt,x0r,ps,m) in mq:
    P("  beta=%.2f  m_q=%.8f   (psi roots rel: %s)"%(b,m," ".join("%.10f"%(p/lt) for p in ps)))
P("")
P("=== does m_q(beta) follow a simple law? ===")
bs=np.array([x[0] for x in mq]); m_=np.array([x[4] for x in mq])
P("  m_q*beta : %s"%(" ".join("%.4f"%(a*b) for a,b in zip(bs,m_))))
P("  m_q/beta : %s"%(" ".join("%.4f"%(a/b) for a,b in zip(bs,m_))))
P("  ln(m_q) vs ln(beta) slope (last 5 pts): %.4f"%
  np.polyfit(np.log(bs[-5:]),np.log(m_[-5:]),1)[0])
OUT.close()
