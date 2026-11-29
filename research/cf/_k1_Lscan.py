import numpy as np, io, sys
from math import comb
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_k1_Lscan.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
def build(Lx,Ly,Lz):
    n2=Lx*Ly*Lz
    def sid(x,y,z): return (x*Ly+y)*Lz+z
    def lid(x,y,z,d): return d*n2+sid(x%Lx,y%Ly,z%Lz)
    NL=3*n2; plaq=[]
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
    return NL,plaq,tp,n2
def wht(a):
    n=a.size; h=1
    while h<n:
        v=a.reshape(-1,2,h); t=v[:,0,:]-v[:,1,:]; v[:,0,:]+=v[:,1,:]; v[:,1,:]=t; h*=2
    return a
P("dimcheck: assert NL=3*LxLyLz, plaq=C(3,2)*LxLyLz, tp=NL, and report NL/plaq/tp")
P("")
P("%-10s %-4s %-5s %-6s %-18s %-10s %-10s"%("shape","NL","plaq","tp","1-<q>","r_fit","A"))
for (Lx,Ly,Lz) in ((3,1,1),(4,1,1),(5,1,1),(2,1,1),(2,2,1)):
    NL,plaq,tp,n2=build(Lx,Ly,Lz); N=2**NL
    assert NL==3*Lx*Ly*Lz and len(plaq)==comb(3,2)*Lx*Ly*Lz and len(tp)==NL
    if N>4096: 
        P("%-10s %-4d %-5d %-6d   (skip: N=%d too big for dense)"%("(%d,%d,%d)"%(Lx,Ly,Lz),NL,len(plaq),len(tp),N)); continue
    idx=np.arange(N,dtype=np.int64)
    vals=[]
    for beta in (1.0,1.25,1.5,1.75,2.0):
        F=np.zeros(N,dtype=np.float64)
        for u0 in range(2**n2):
            u0d=[(u0//(2**s))%2 for s in range(n2)]
            d=np.zeros(NL)
            for (s1,s2,ll) in tp: d[ll]+= 1.0 if u0d[s1]==u0d[s2] else -1.0
            arr=np.ones(1)
            for ll in range(NL):
                n=arr.size; a=np.exp(beta*d[ll]); b=np.exp(-beta*d[ll])
                new=np.empty(2*n); new[:n]=arr*a; new[n:]=arr*b; arr=new
            F+=arr
        Fh=wht(F); del F
        Mf=np.ones(N,dtype=np.float64)
        for pl in plaq:
            t=np.zeros(N,dtype=np.int64)
            for l in pl: t^=((idx>>l)&1)
            qq=1.0-2.0*t.astype(np.float64); del t
            Mf*=np.exp(-beta/2*(1.0-qq)); del qq
        ii=np.arange(N)
        T=np.empty((N,N),dtype=np.float64)
        for a in range(N): T[a,:]=Mf[a]*Fh[ii^a]*Mf
        del ii
        if np.max(np.abs(T-T.T))<1e-10:
            ev,V=np.linalg.eigh(T)
        else:
            ev,V=np.linalg.eig(T); ev=np.real(ev)
        o=np.argsort(ev)[::-1]; ev=ev[o]; V=np.real(V[:,o])
        phi=np.real(V[:,0]); phi/=np.linalg.norm(phi)
        p2=phi*phi; Z=float(p2.sum())
        t=np.zeros(N,dtype=np.int64)
        for l in plaq[0]: t^=((idx>>l)&1)
        q=1.0-2.0*t.astype(np.float64)
        mq=float((p2*q).sum())/Z
        vals.append((beta,1.0-mq))
        del Fh,Mf,T,ev,V,phi,p2,q
    # fit log(1-<q>) = log A - r beta
    bs=np.array([v[0] for v in vals]); ls=np.log(np.array([v[1] for v in vals]))
    r,la=np.polyfit(bs,ls,1)
    P("%-10s %-4d %-5d %-6d %-18.6e %-10.4f %-10.4e"%("(%d,%d,%d)"%(Lx,Ly,Lz),NL,len(plaq),len(tp),vals[-1][1],-r,np.exp(la)))
    P("           data: "+"  ".join("b=%.2f:%.4e"%(b,v) for b,v in vals))
    del idx
P("")
P("(2,2,1) above is k=2 -> expect r=8 ; the k=1 shapes (3,1,1),(4,1,1),(5,1,1) are the test")
OUT.close()
