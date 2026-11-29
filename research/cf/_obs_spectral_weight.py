import numpy as np, io, sys
from math import comb
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_obs_spectral_weight.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): (2,2,1) -> NL=3*4=12 ; plaq=C(3,2)*4=12 ; tp=12")
Lx,Ly,Lz=2,2,1; n2=Lx*Ly*Lz; NL=3*n2
assert NL==12 and comb(3,2)*n2==12
def sid(x,y,z): return (x*Ly+y)*Lz+z
def lid(x,y,z,d): return d*n2+sid(x%Lx,y%Ly,z%Lz)
plaq=[]; meta=[]
for x in range(Lx):
    for y in range(Ly):
        for z in range(Lz):
            for (a,b) in ((0,1),(0,2),(1,2)):
                e1=[0,0,0]; e2=[0,0,0]; e1[a]=1; e2[b]=1
                plaq.append([lid(x,y,z,a),lid(x+e1[0],y+e1[1],z+e1[2],b),
                             lid(x,y,z,b),lid(x+e2[0],y+e2[1],z+e2[2],a)])
                meta.append((x,y,z,a,b))
tp=[]
for x in range(Lx):
    for y in range(Ly):
        for z in range(Lz):
            for d,dd in enumerate(((1,0,0),(0,1,0),(0,0,1))):
                tp.append((sid(x,y,z),sid((x+dd[0])%Lx,(y+dd[1])%Ly,(z+dd[2])%Lz),lid(x,y,z,d)))
P("  len(plaq)=%d  len(tp)=%d  NL=%d"%(len(plaq),len(tp),NL))
def wht(a):
    n=a.size; h=1
    while h<n:
        v=a.reshape(-1,2,h); t=v[:,0,:]-v[:,1,:]; v[:,0,:]+=v[:,1,:]; v[:,1,:]=t; h*=2
    return a
N=2**NL
ii=np.arange(N,dtype=np.int64)
QM=np.zeros((N,len(plaq)),dtype=np.float64)
for a,pl in enumerate(plaq):
    t=np.zeros(N,dtype=np.int64)
    for l in pl: t^=((ii>>l)&1)
    QM[:,a]=1.0-2.0*t.astype(np.float64); del t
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
P("")
P("top eigenvalues ratio: "+" ".join("%.8f"%x for x in r[:10]))
D0=[i for i in range(N) if r[i]>1-1e-10]
q=len(D0)
P("degenerate top set size q=%d ; first non-degenerate index = %d, gap = %.6f"%(q,q,-np.log(r[q])))
P("")
# candidate observables
cands={}
cands["q0 (single plaquette)"]=QM[:,0]
cands["sum_P q_P (zero momentum)"]=QM.sum(axis=1)
# nearest-neighbour product over pairs sharing a link
adj=[]
for a in range(len(plaq)):
    for b in range(a+1,len(plaq)):
        if len(set(plaq[a])&set(plaq[b]))>0: adj.append((a,b))
P("adjacent plaquette pairs: %d"%len(adj))
cands["sum_adj q_P q_P'"]=np.array([sum(QM[:,a]*QM[:,b] for (a,b) in adj)])
# a second-neighbour (distant) pair product
far=[]
for a in range(len(plaq)):
    for b in range(a+1,len(plaq)):
        if len(set(plaq[a])&set(plaq[b]))==0: far.append((a,b))
P("disjoint plaquette pairs: %d"%len(far))
if far:
    cands["sum_far q_P q_P'"]=np.array([sum(QM[:,a]*QM[:,b] for (a,b) in far[:40])])
P("")
P("%-32s %-14s %-14s %-14s"%("observable","w_0","w_q(first nondeg)","w_q/w_total"))
for name,O in cands.items():
    Ov=O-np.mean(O)
    w=np.zeros(N)
    for a in D0:
        proj=V[:,a]*1.0
        amp=(V.T@(V[:,a]*Ov))   # <phi_b|O|phi_i>
        w+=amp*amp
    tot=w.sum()
    P("%-32s %-14.4e %-14.4e %-14.6f"%(name,w[0],w[q],w[q]/tot if tot>0 else 0.0))
    P("        w in first 6 (>=q) : "+" ".join("%.3e"%x for x in w[q:q+6]))
OUT.close()
