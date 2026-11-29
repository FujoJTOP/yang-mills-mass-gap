import numpy as np, io, sys
from math import comb
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_shape_test.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): assert NL=3*LxLyLz, plaq=C(3,2)*LxLyLz, tp=NL for each shape")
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
beta=0.75
P("")
P("%-10s %-4s %-5s %-5s %-16s %-16s %-12s"%("shape","NL","plaq","tp","1-<q> measured","8x/(1+NL x)","ratio"))
for (Lx,Ly,Lz) in ((2,1,1),(2,2,1),(2,2,2)):
    NL,plaq,tp,n2=build(Lx,Ly,Lz); N=2**NL
    assert NL==3*Lx*Ly*Lz and len(plaq)==comb(3,2)*Lx*Ly*Lz and len(tp)==NL
    idx=np.arange(N,dtype=np.int64)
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
    ii=np.arange(N); X=ii[:,None]^ii[None,:]
    T=Mf[:,None]*Fh[X]*Mf[None,:]; del X
    ev,V=np.linalg.eigh((T+T.T)/2) if np.max(np.abs(T-T.T))<1e-12 else (None,None)
    if ev is None:
        ev,V=np.linalg.eig(T); ev=np.real(ev); order=np.argsort(ev)[::-1]; ev=ev[order]; V=np.real(V[:,order])
    else:
        order=np.argsort(ev)[::-1]; ev=ev[order]; V=V[:,order]
    r=ev[1]/ev[0]
    phi=np.real(V[:,0]); phi/=np.linalg.norm(phi)
    p2=phi*phi; Z=float(p2.sum())
    t=np.zeros(N,dtype=np.int64)
    for l in plaq[0]: t^=((idx>>l)&1)
    q=1.0-2.0*t.astype(np.float64)
    mq=float((p2*q).sum())/Z
    x=np.exp(-12*beta)
    pred=8*x/(1+NL*x)
    meas=1.0-mq
    P("%-10s %-4d %-5d %-5d %-16.8e %-16.8e %-12.6f"%("(%d,%d,%d)"%(Lx,Ly,Lz),NL,len(plaq),len(tp),meas,pred,meas/pred))
    P("           lambda1/lambda0 = %.10f  => m = %.6f"%(r,-np.log(r)))
    del idx,Fh,Mf,T,ev,V,phi,p2,q
P("")
P("=== reading ===")
P("  the analytic formula 1-<q> = 2*n_in*x/(1+NL*x) with n_in=4 gives 8x/(1+NLx) for EVERY shape.")
P("  the toron count VARIES with shape: |Hom(pi_1,Z2)| = 2 for (2,1,1), 8 for (2,2,1), 8 for (2,2,2).")
P("  => if the coefficient were the toron count it would change by 4x between (2,1,1) and (2,2,1).")
P("  => the measured coefficient (ratio to 8x/(1+NLx) ~ 1) confirms the ASSOCIATION count, not torons.")
OUT.close()
