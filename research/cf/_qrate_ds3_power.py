import numpy as np, io, sys, itertools, time
from math import comb
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_qrate_ds3_power.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): d_s=3, L=2 -> NL=24 ; plaq=24 ; tp=24")
d_s=3; L=2; ns=L**d_s; NL=d_s*ns; N=1<<NL
assert NL==24 and comb(3,2)*ns==24
P("EST PEAK: ~0.9 GB (Fh,Mf,Q,2 work vectors) -- power iteration, no ARPACK")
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
beta=0.7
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
def Tfull(v, buf):
    np.multiply(Mf,v,out=buf)
    wht(buf); np.multiply(buf,Fh,out=buf); wht(buf)
    np.multiply(buf,1.0/N,out=buf)
    return Mf*buf
buf=np.empty(N)
P("  power iteration for phi_0 ...")
v=np.ones(N)
for it in range(60):
    w=Tfull(v,buf)
    v=w/np.linalg.norm(w)
lam0=float(v@Tfull(v,buf))/float(v@v)
P("  lambda_0 = %.10e   (after 60 power iterations)"%lam0)
phi0=v.copy()
Z=float((phi0*phi0).sum())
mq=float((phi0*phi0*Q).sum())/Z
var=float((phi0*phi0*Q*Q).sum())/Z-mq*mq
P("  <q> = %.12f   Var(q) = %.10e"%(mq,var))
P("")
u=Q*phi0
c=[]
P("  %-4s %-20s %-20s"%("t","<q_0 q_t>","centered"))
for t in range(0,13):
    val=float((Q*phi0)@u)/Z
    c.append(val)
    P("  %-4d %-20.10e %-20.10e"%(t,val,val-mq*mq))
    u=Tfull(u,buf)/lam0
c=np.array(c)
P("")
P("  local rates -ln((c(t)-c_inf)/(c(t-1)-c_inf)) with c_inf = <q>^2:")
prev=None
for t in range(1,13):
    d=c[t]-mq*mq; d0=c[t-1]-mq*mq
    if d>0 and d0>0:
        P("     t=%-2d  rate = %.6f"%(t,-np.log(d/d0)))
P("")
P("  alternatively with c_inf = c(12):")
cinf=c[12]
for t in range(9,13):
    d=c[t]-cinf; d0=c[t-1]-cinf
    if d>0 and d0>0: P("     t=%-2d  rate = %.6f"%(t,-np.log(d/d0)))
P("")
P("  reference (d_s=2, beta=0.7): m_q(L=2)=2.303780, m_q(L=3)=1.478157")
OUT.close()
