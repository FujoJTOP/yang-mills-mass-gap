import numpy as np, io, sys, itertools
from math import comb
import sympy as sp
from collections import defaultdict
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_mphys_closed_form.out","w",encoding="utf-8")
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
A=np.zeros((ns,NL),dtype=np.int64)
for v,xs in enumerate(sites):
    for a in range(d_s):
        A[v,lid(xs,a)]^=1
        z=list(xs); z[a]=(xs[a]-1)%L
        A[v,lid(z,a)]^=1
M=A.copy()%2; piv=[]; r=0
for c in range(NL):
    p=None
    for i in range(r,ns):
        if M[i,c]==1: p=i; break
    if p is None: continue
    M[[r,p]]=M[[p,r]]
    for i in range(ns):
        if i!=r and M[i,c]==1: M[i]=(M[i]+M[r])%2
    piv.append(c); r+=1
free=[c for c in range(NL) if c not in piv]
basis=[]
for fc in free:
    v=np.zeros(NL,dtype=np.int64); v[fc]=1
    for i,pc in enumerate(piv):
        if M[i,fc]==1: v[pc]^=1
    basis.append(v)
kern=set()
for cv in itertools.product([0,1],repeat=len(basis)):
    v=np.zeros(NL,dtype=np.int64)
    for i,c in enumerate(cv):
        if c: v^=basis[i]
    kern.add(int(sum(int(v[l])<<l for l in range(NL))))
seen=set(); cs=[]
for s in range(N):
    if s in seen: continue
    c=sorted([s^x for x in span]); cs.append(c); seen|=set(c)
inside=[i for i,c in enumerate(cs) if set(c)<=set(kern)]
P("dimcheck: d_s=2 L=2 (3+1 dims): NL=%d plaq=%d tp=%d N=%d ; inside=%s"%(NL,len(plaq),NL,N,inside))
P("")
P("=== THEOREM (closed form of the 4 nonzero blocks) ===")
P("  lambda_top^{coset0}   = t^8 + 4 t^6 tau^4 + 4 t^4 tau^8 + 16 t^4 tau^4 + 2 t^4 + 4 t^2 tau^4 + 1")
P("  coset29 spectrum      = tau^4 (t^2-1)^4  (x6) , tau^4 (t+1)^8 , tau^4 (t-1)^8")
P("  coset5 & 24 spectrum  = tau^2 (t^2-1)^4 , tau^4 (t^2-1)^4 (x4) , tau^6 (t^2-1)^4 , x_pm")
P("  where x_pm are the roots of  x^2 - S x + tau^8 (t^2-1)^8 = 0")
P("  S = (tau^6+tau^2)(u^4+1) + (12 tau^6+32 tau^4+12 tau^2)(u^3+u) + (38 tau^6+64 tau^4+38 tau^2) u^2 ,  u=t^2")
P("")
def Sfun(tv,tauv):
    u=tv*tv
    return ((tauv**6+tauv**2)*(u**4+1) + (12*tauv**6+32*tauv**4+12*tauv**2)*(u**3+u)
            + (38*tauv**6+64*tauv**4+38*tauv**2)*u**2)
# numeric verification of block tops against the closed form
P("=== verification: closed form vs explicit diagonalisation of T ===")
P("%-6s %-22s %-22s %-22s %-14s"%("beta","top0 (exact diag)","top0 (closed form)","top5 (closed form)","m_phys cf"))
chi=np.zeros((N,N))
for S in range(N): chi[:,S]=np.array([(-1.0)**(bin(u&S).count("1")%2) for u in range(N)])
import math
mp=[]
for beta in (0.3,0.5,0.7,0.9,1.2,1.5):
    ii=np.arange(N,dtype=np.int64)
    F=np.zeros(N)
    for u0 in range(1<<ns):
        u0d=[(u0>>s)&1 for s in range(ns)]
        d=np.zeros(NL)
        for (s1,s2,ll) in [ (idx[tuple(xs)],idx[tuple(y)],lid(xs,a)) for xs in sites for a in range(d_s) for y in [tuple((xs[b]+(1 if b==a else 0))%L for b in range(d_s))] ]:
            d[ll]+= 1.0 if u0d[s1]==u0d[s2] else -1.0
        arr=np.ones(1)
        for ll in range(NL):
            nn=arr.size; a1=np.exp(beta*d[ll]); b1=np.exp(-beta*d[ll])
            new=np.empty(2*nn); new[:nn]=arr*a1; new[nn:]=arr*b1; arr=new
        F+=arr
    Q=np.zeros(N)
    for pl in plaq:
        tt=np.zeros(N,dtype=np.int64)
        for l in pl: tt^=((ii>>l)&1)
        Q+=1.0-2.0*tt.astype(np.float64); del tt
    Q/=len(plaq); del ii
    Mf=np.exp(-beta/2*(len(plaq)-Q*len(plaq)))
    T=Mf[:,None]*F[np.arange(N)[None,:]^np.arange(N)[:,None]]*Mf[None,:]
    T=0.5*(T+T.T)
    W=(chi@T@chi)/N; W=0.5*(W+W.T)
    evW=np.sort(np.linalg.eigvalsh(W))[::-1]; lam0=evW[0]
    ids=np.array(cs[5]); top5=np.max(np.linalg.eigvalsh(W[np.ix_(ids,ids)]))/lam0
    tv=np.tanh(beta/2); tauv=np.tanh(beta)
    cf0=tv**8+4*tv**6*tauv**4+4*tv**4*tauv**8+16*tv**4*tauv**4+2*tv**4+4*tv**2*tauv**4+1
    d4=tauv**4*(tv**2-1)**4
    S=Sfun(tv,tauv)
    xp=(S+math.sqrt(S*S-4*d4*d4))/2
    cf5=xp/cf0                      # top5/top0 in closed form (same prefactors cancel)
    m=-math.log(cf5)
    mp.append((beta,top5,m))
    P("%-6.2f %-22.10f %-22.10f %-22.10f %-14.10f"%(beta,lam0,cf0,cf5,m))
    P("        measured top5/top0 = %.10f   ->  m_phys = %.10f"%(top5,-math.log(top5)))
    del T,W
P("")
P("=== m_phys closed form vs measured (m_phys) ===")
for (b,t5,m) in mp:
    P("  beta=%.2f  closed=%.10f  measured=%.10f  diff=%.2e"%(b,m,-math.log(t5),abs(m-(-math.log(t5)))))
OUT.close()
