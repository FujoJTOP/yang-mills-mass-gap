import numpy as np, io, sys
from math import comb
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_polyakov_weight.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): (2,2,1) -> NL=3*4=12 ; plaq=C(3,2)*4=12 ; tp=12")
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
def linkbit(l):
    return 1.0-2.0*(((ii>>l)&1).astype(np.float64))
QM=np.zeros((N,len(plaq)),dtype=np.float64)
for a,pl in enumerate(plaq):
    QM[:,a]=linkbit(pl[0])*linkbit(pl[1])*linkbit(pl[2])*linkbit(pl[3])
# spatial Polyakov loops: product of links in direction d along the whole torus
# for (2,2,1): direction 2 has L_z=1 -> P_z(x,y) = U_2(x,y,0)  (one link)
Pz=np.zeros(N,dtype=np.float64)
for x in range(Lx):
    for y in range(Ly):
        Pz+=linkbit(lid(x,y,0,2))
# direction 0 has L_x=2 -> P_x(y) = U_0(0,y,0)U_0(1,y,0)
Px=np.zeros(N,dtype=np.float64)
for y in range(Ly):
    Px+=linkbit(lid(0,y,0,0))*linkbit(lid(1,y,0,0))
Py=np.zeros(N,dtype=np.float64)
for x in range(Lx):
    Py+=linkbit(lid(x,0,0,1))*linkbit(lid(x,1,0,1))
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
P("q=%d  gap index=%d  gap=%.6f"%(q,q,-np.log(r[q])))
P("")
cands={"q0":linkbit(plaq[0][0])*linkbit(plaq[0][1])*linkbit(plaq[0][2])*linkbit(plaq[0][3]),
       "sum q_P":QM.sum(axis=1),
       "P_z = sum U_2(x,y)":Pz,
       "P_x (winding x)":Px,
       "P_y (winding y)":Py}
P("%-22s %-42s %-12s %-12s %-10s %-12s"%("observable","w profile (i=q..q+5)","w_q/tot","argmax","lam/lam0","-ln"))
for name,O in cands.items():
    Ov=O-O.mean()
    if np.abs(Ov).max()==0:
        P("%-22s (constant)"%name); continue
    w=np.zeros(N)
    for a in D0:
        amp=V.T@(V[:,a]*Ov); w+=amp*amp
    tot=w.sum(); idx=int(np.argmax(w[q:])+q)
    P("%-22s %-42s %-12.3e %-12d %-10.3e %-12.4f"%(
        name," ".join("%.1e"%x for x in w[q:q+6]),w[q]/tot if tot>0 else 0,idx,r[idx],-np.log(r[idx])))
P("")
P("=== reading ===")
P("  if a Polyakov observable has w_q/tot ~ O(1), the gap mode carries Polyakov charge and")
P("  only winding observables see it. that would explain the exact decoupling of q.")
OUT.close()
