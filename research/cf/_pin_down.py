import numpy as np, io, sys, itertools
from math import comb
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_pin_down.out","w",encoding="utf-8")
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
chi=np.zeros((N,N))
for S in range(N):
    chi[:,S]=np.array([(-1.0)**(bin(u&S).count("1")%2) for u in range(N)])
# T built with kernel F (config space)
T=Mf[:,None]*F[np.arange(N)[None,:]^np.arange(N)[:,None]]*Mf[None,:]
P("")
P("STEP A: (1/N) sum_{U,V} T[U,V]  =  %.10e"%(T.sum()/N))
P("STEP B: closed form at (0,0)    =  %.10e"%(sum(mh[B]*mh[B]*Fh[B] for B in range(N) if abs(mh[B])>1e-14)))
vv=np.zeros(1)
# brute (0,0): (1/N) sum Mf(U) F(U^V) Mf(V)
bf=0.0
for U in range(N):
    for V in range(N):
        bf+= Mf[U]*F[U^V]*Mf[V]
P("STEP C: brute (1/N)sum Mf F Mf =  %.10e"%(bf/N))
P("")
P("STEP D: Wref[0,0] = (chi.T @ T @ chi)/N at [0,0] = %.10e"%(chi[:,0]@T@chi[:,0]/N))
P("")
P("=> A, C, D should all agree (chi_0 = 1).")
P("")
P("STEP E: is T symmetric? max|T-T.T| = %.3e"%np.max(np.abs(T-T.T)))
P("STEP F: T[0,0] = %.10e ; Mf[0]^2 F[0] = %.10e"%(T[0,0],Mf[0]**2*F[0]))
P("STEP G: F[0] = %.10e ; Fh[0]/N = %.10e  (should be equal : F[0]=(1/N)sum_S Fh[S])"%(F[0],Fh[0]/N))
P("        F[0] vs (1/N)sum_S Fh[S] = %.10e"%Fh.sum()/N)
P("STEP H: sum_S Fh[S] = %.10e ; N*F[0] = %.10e"%(Fh.sum(),N*F[0]))
OUT.close()
