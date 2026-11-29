import numpy as np, io, sys, time
from math import comb
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_C2_Ldependence.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): assert NL=d_s*L^d_s, plaq=C(3,2)*L^d_s, tp=NL for each shape")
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
P("  %-10s %-4s %-5s %-4s %-8s %-16s %-10s"%("shape","NL","plaq","tp","beta","c_inf","rates"))
for (Lx,Ly,Lz) in ((2,2,1),(2,1,1)):
    NL,plaq,tp,n2=build(Lx,Ly,Lz); N=2**NL
    assert NL==3*Lx*Ly*Lz and len(plaq)==comb(3,2)*Lx*Ly*Lz and len(tp)==NL
    P("  --- shape=(%d,%d,%d) NL=%d plaq=%d tp=%d N=%d ---"%(Lx,Ly,Lz,NL,len(plaq),len(tp),N))
    idx=np.arange(N,dtype=np.int64)
    for beta in (0.75,1.0,1.25):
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
            for l in pl: t^=((idx>>l)&1)
            qq=1.0-2.0*t.astype(np.float64); del t
            Mf*=np.exp(-beta/2*(1.0-qq)); del qq
        ii=np.arange(N)
        T=np.empty((N,N),dtype=np.float64)
        for a in range(N): T[a,:]=Mf[a]*Fh[ii^a]*Mf
        del ii
        T=0.5*(T+T.T)
        ev,V=np.linalg.eigh(T)
        o=np.argsort(ev)[::-1]; ev=ev[o]; V=V[:,o]
        lam0=ev[0]
        phi0=V[:,0]
        # q on plaquette 0
        t=np.zeros(N,dtype=np.int64)
        for l in plaq[0]: t^=((idx>>l)&1)
        q=1.0-2.0*t.astype(np.float64)
        p2=phi0*phi0
        mq=float((p2*q).sum())
        # a_i = sum_x phi0(x) q(x) phi_i(x) = (phi0*q) . phi_i
        w=phi0*q
        ai=w@V                       # (N,)
        cs=[]; TMAX=9
        for tt in range(TMAX+1):
            cs.append(float(np.sum((ev/lam0)**tt * ai*ai)) - mq*mq)
        cs=np.array(cs)
        cinf=float(np.mean(cs[TMAX-2:TMAX+1]))
        rates=[]
        prev=None
        for tt in range(1,TMAX+1):
            dd=cs[tt]-cinf
            if prev is not None and dd>0 and prev>0: rates.append(-np.log(dd/prev))
            prev=dd
        P("  %-10s %-4d %-5d %-4d %-8.2f %-16.6e %s"%("(%d,%d,%d)"%(Lx,Ly,Lz),NL,len(plaq),len(tp),beta,cinf,
            " ".join("%.4f"%r for r in rates)))
        P("        Var(q)=%.10e  <q>=%.12f  c(0)=%.6e"%(float((p2*q*q).sum())-mq*mq,mq,cs[0]))
        del Fh,Mf,T,ev,V,phi0,p2,q,ai
    del idx
P("")
P("=== reading ===")
P("  m is read from the local slope of c(t)-c_inf at large t.")
P("  C-2 needs m to be L-INDEPENDENT. compare the last few rates across shapes.")
OUT.close()
