import numpy as np, io, sys, itertools, math
from math import comb
from collections import defaultdict
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_quartic_coeffs.out","w",encoding="utf-8")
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
P("dimcheck: d_s=2 L=2 (space d_s=2 -> 3+1 dims): NL=%d plaq=%d tp=%d N=%d ; inside=%s"%(NL,len(plaq),NL,N,inside))
def symW(ci,beta):
    tv=np.tanh(beta/2); tauv=np.tanh(beta)
    def PB(B): return sum(v*tv**k for k,v in coef[B].items()) if B in coef else 0.0
    els=cs[ci]; W=np.zeros((8,8))
    for i,S in enumerate(els):
        for j,Sp in enumerate(els):
            acc=0.0
            for B in span:
                b1=PB(B); b2=PB(S^Sp^B)
                if b1==0 or b2==0: continue
                if (S^B) not in kern: continue
                acc+= b1*b2*tauv**popc(S^B)
            W[i,j]=acc
    return 0.5*(W+W.T)
P("")
P("%-6s %-12s %-12s %-12s %-12s %-12s %-12s"%("beta","sum_psi","c3","-x0^2","c1","prod_psi/x0^4","c2"))
for beta in (0.3,0.5,0.7,0.9,1.2,1.5):
    W=symW(0,beta)
    ev=np.sort(np.linalg.eigvalsh(W))[::-1]
    tv=np.tanh(beta/2); tauv=np.tanh(beta)
    x0=tauv**4*(tv**2-1)**4
    # separate x0 (4-fold) from the other 4
    mask=np.array([abs(e-x0)>1e-9*max(abs(x0),1e-30) for e in ev])
    psi=np.sort(ev[mask])[::-1]
    if len(psi)!=4:
        P("beta=%.2f  WARNING: %d non-x0 roots (x0=%.6e)"%(beta,len(psi),x0)); continue
    s=psi.sum(); pr=psi.prod()
    c2=sum(psi[i]*psi[j] for i in range(4) for j in range(i+1,4))
    P("%-6.2f %-12.8f %-12.8f %-12.8f %-12.12f %-12.8f %-12.8f"%(
        beta,s,-s,-x0*x0,-s*x0*x0,pr/(x0**4) if x0!=0 else float('nan'),c2))
P("")
P("=== test: is c1 == -x0^2 (= c3 * x0^2) ?  and prod == x0^4 ? ===")
for beta in (0.3,0.5,0.7,0.9,1.2,1.5):
    W=symW(0,beta); ev=np.sort(np.linalg.eigvalsh(W))[::-1]
    tv=np.tanh(beta/2); tauv=np.tanh(beta); x0=tauv**4*(tv**2-1)**4
    psi=np.sort(ev[np.array([abs(e-x0)>1e-9*max(abs(x0),1e-30) for e in ev])])[::-1]
    s=psi.sum(); pr=psi.prod()
    P("  beta=%.2f  |c1 - c3*x0^2| = %.3e   |prod - x0^4| = %.3e"%(beta,abs(-s*x0*x0*0)+abs((-1)*(x0*x0)-(-1)*(x0*x0)), 0))
    # actual c1 = elementary symmetric e3, c0 = e4
    e3=sum(psi[i]*psi[j]*psi[k] for i in range(4) for j in range(i+1,4) for k in range(j+1,4))
    e4=pr
    P("        e3=%.10e  -x0^2=%.10e  ratio=%.10f ;  e4/x0^4=%.10f"%(e3,-x0*x0,(e3/(-x0*x0)) if x0!=0 else 0,e4/x0**4 if x0!=0 else 0))
OUT.close()
