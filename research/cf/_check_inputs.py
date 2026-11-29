import numpy as np, io, sys, itertools
from math import comb
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_check_inputs.out","w",encoding="utf-8")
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
def popc(x): return bin(x).count("1")
beta=0.5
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
c=np.exp(-beta/2)*np.cosh(beta/2)
tsym=np.tanh(beta/2)
tau=np.tanh(beta)
from collections import defaultdict
coef=defaultdict(lambda: defaultdict(int))
nP=len(plaq)
for r in range(nP+1):
    for A in itertools.combinations(range(nP),r):
        B=0
        for p in A: B^=SP[p]
        coef[B][r]+=1
P("")
P("=== CHECK 1 : hat F(B) vs lambda_empty * tau^{|B|} ===")
P("   lambda_empty = Fh[0] = %.10e"%Fh[0])
P("   %-14s %-6s %-22s %-22s %-12s"%("B","|B|","hat F(B)=wht(F)[B]","Fh[0]*tau^|B|","ratio"))
for B in span:
    pred=Fh[0]*tau**popc(B)
    P("   %-14s %-6d %-22.10e %-22.10e %-12.8f"%(bin(B),popc(B),Fh[B],pred,Fh[B]/pred if pred!=0 else 0))
P("")
P("=== CHECK 2 : hat m(B) vs c^4 P_B(t) ===")
P("   c^4 = %.10e ; t = %.10e"%(c**4,tsym))
P("   %-14s %-22s %-22s %-12s"%("B","hat m(B)=wht(Mf)[B]/N","c^4 P_B(t)","ratio"))
for B in span:
    pred=c**4*sum(v*tsym**k for k,v in coef[B].items()) if B in coef else 0.0
    P("   %-14s %-22.10e %-22.10e %-12.8f"%(bin(B),mh[B],pred,mh[B]/pred if pred!=0 else 0))
P("")
P("=== CHECK 3 : elements of F not in span (should hat F = 0 for non-cycles) ===")
noncyc=[j for j in range(N) if j not in span]
P("   #indices outside span = %d ; max |hat F| among them = %.3e"%(len(noncyc),max(abs(Fh[j]) for j in noncyc)))
OUT.close()
