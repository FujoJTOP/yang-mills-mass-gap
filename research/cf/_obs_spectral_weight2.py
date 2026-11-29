import numpy as np, io, sys
from math import comb
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_obs_spectral_weight2.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): (2,2,1) -> NL=12 ; plaq=12 ; tp=12")
Lx,Ly,Lz=2,2,1; n2=Lx*Ly*Lz; NL=3*n2
assert NL==12 and comb(3,2)*n2==12
def sid(x,y,z): return (x*Ly+y)*Lz+z
def lid(x,y,z,d): return d*n2+sid(x%Lx,y%Ly,z%Lz)
plaq=[]
for x in range(Lx):
    for y in range(Ly):
        for z in range(Lz):
            for (a,b) in ((0,1),(0,2),(1,2)):
                e1=[0,0,0]; e2=[0,0,0]; e1[a]=1; e2[b]=1
                plaq.append([lid(x,y,z,a),lid(x+e1[0],y+e1[1],z+e1[2],b),
                             lid(x,y,z,b),lid(x+e2[0],y+e2[1],z+e2[2],a)])
tp=[]
for x in range(Lx):
    for y in range(Ly):
        for z in range(Lz):
            for d,dd in enumerate(((1,0,0),(0,1,0),(0,0,1))):
                tp.append((sid(x,y,z),sid((x+dd[0])%Lx,(y+dd[1])%Ly,(z+dd[2])%Lz),lid(x,y,z,d)))
def wht(a):
    n=a.size; h=1
    while h<n:
        v=a.reshape(-1,2,h); t=v[:,0,:]-v[:,1,:]; v[:,0,:]+=v[:,1,:]; v[:,1,:]=t; h*=2
    return a
N=2**NL; ii=np.arange(N,dtype=np.int64)
QM=np.zeros((N,len(plaq)),dtype=np.float64)
for a,pl in enumerate(plaq):
    t=np.zeros(N,dtype=np.int64)
    for l in pl: t^=((ii>>l)&1)
    QM[:,a]=1.0-2.0*t.astype(np.float64); del t
# link signs (for Wilson loops): a plaquette is the product of 4 link signs
def build(beta):
    F=np.zeros(N,dtype=np.float64)
    for u0 in range(2**n2):
        u0d=[(u0//(2**s))%2 for s in range(n2)]
        d=np.zeros(NL)
        for (s1,s2,ll) in tp: d[ll]+= 1.0 if u0d[s1]==u0d[s2] else -1.0
        arr=np.ones(1)
        for ll in range(NL):
            nn=arr.size; a=np.exp(beta*d[ll]); b=np.exp(-beta*d[ll])
            new=np.empty(2*nn); new[:nn]=arr*a; new[nn:]=arr*b; arr=new
        F+=arr
    Fh=wht(F); del F
    Mf=np.ones(N,dtype=np.float64)
    for pl in plaq:
        t=np.zeros(N,dtype=np.int64)
        for l in pl: t^=((ii>>l)&1)
        qq=1.0-2.0*t.astype(np.float64); del t
        Mf*=np.exp(-beta/2*(1.0-qq)); del qq
    return Fh,Mf
beta=1.0
Fh,Mf=build(beta)
T=np.empty((N,N),dtype=np.float64)
for a in range(N): T[a,:]=Mf[a]*Fh[ii^a]*Mf
T=0.5*(T+T.T)
ev,V=np.linalg.eigh(T)
o=np.argsort(ev)[::-1]; ev=ev[o]; V=V[:,o]
r=ev/ev[0]
D0=[i for i in range(N) if r[i]>1-1e-10]; q=len(D0)
P("q=%d  first nondeg index=%d  gap=%.6f"%(q,q,-np.log(r[q])))
P("")
adj=[(a,b) for a in range(len(plaq)) for b in range(a+1,len(plaq)) if len(set(plaq[a])&set(plaq[b]))>0]
far=[(a,b) for a in range(len(plaq)) for b in range(a+1,len(plaq)) if len(set(plaq[a])&set(plaq[b]))==0]
P("adj pairs=%d  far pairs=%d"%(len(adj),len(far)))
cands={}
cands["q0"]=QM[:,0]
cands["sum q_P"]=QM.sum(axis=1)
cands["sum_adj q q"]=sum(QM[:,a]*QM[:,b] for (a,b) in adj)
cands["sum_far q q"]=sum(QM[:,a]*QM[:,b] for (a,b) in far)
cands["sum q^2 (const)"]=(QM*QM).sum(axis=1)
cands["(sum q)^2"]=(QM.sum(axis=1))**2
# Wilson loop: a 1x1 loop IS a plaquette. try a 2-plaquette "rectangle" in the (0,1) plane
# for (2,2,1) a 2x1 rectangle uses two adjacent plaquettes: product of their signs
cands["rect 2x1 (prod of 2 adj)"]=np.prod(np.stack([QM[:,a] for a in range(2)]),axis=0)
P("")
P("%-28s %-12s %-12s %-12s %-10s %-10s"%("observable","w_0","w_q","w_q/tot","argmax_i>=q","lam/lam0"))
for name,O in cands.items():
    Ov=O-O.mean()
    if np.abs(Ov).max()==0:
        P("%-28s  (constant)"%name); continue
    w=np.zeros(N)
    for a in D0:
        amp=V.T@(V[:,a]*Ov)
        w+=amp*amp
    tot=w.sum()
    idx=int(np.argmax(w[q:])+q)
    P("%-28s %-12.4e %-12.4e %-12.3e %-10d %-10.3e"%(name,w[0],w[q],w[q]/tot if tot>0 else 0,idx,r[idx]))
P("")
P("=== reading ===")
P("  w_q/tot large => the observable's correlator decays at the mass gap rate.")
P("  argmax_i>=q tells which eigenvalue actually dominates its non-vacuum weight.")
OUT.close()
