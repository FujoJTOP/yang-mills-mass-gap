import numpy as np, io, sys, time
from scipy.sparse.linalg import LinearOperator, eigsh
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_z2_mass_scan.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("EST PEAK: %.2f GB"%(11*134217728/1e9))
def build(L):
    Lx,Ly,Lz=L; n2=Lx*Ly*Lz
    def sid(x,y,z): return (x*Ly+y)*Lz+z
    def lid(x,y,z,d): return d*n2+sid(x%Lx,y%Ly,z%Lz)
    NL=3*n2; plaq=[]; tp=[]
    for x in range(Lx):
        for y in range(Ly):
            for z in range(Lz):
                for (a,b) in ((0,1),(0,2),(1,2)):
                    e1=[0,0,0]; e2=[0,0,0]; e1[a]=1; e2[b]=1
                    plaq.append([lid(x,y,z,a),lid(x+e1[0],y+e1[1],z+e1[2],b),
                                 lid(x,y,z,b),lid(x+e2[0],y+e2[1],z+e2[2],a)])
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
L=(2,2,2); NL,plaq,tp,n2=build(L); N=2**NL
P("dimcheck: NL=%d plaq=%d tp=%d dL^d=%d"%(NL,len(plaq),len(tp),64))
assert NL==24 and len(plaq)==24 and len(tp)==24
def run(beta,TMAX=9):
    ts=time.time(); idx=np.arange(N,dtype=np.int64)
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
    del idx
    def Tfull(v):
        z=wht(Mf*v); z*=Fh; z=wht(z); z*=1.0/N
        return Mf*z
    A=LinearOperator((N,N),matvec=Tfull,dtype=np.float64)
    vals,vecs=eigsh(A,k=1,which='LA',ncv=8,tol=1e-13,maxiter=400)
    lam0=float(vals[0]); phi=vecs[:,0].copy(); del vecs
    phi/=np.linalg.norm(phi)
    for _ in range(6): phi=Tfull(phi); phi/=np.linalg.norm(phi)
    del A
    idx=np.arange(N,dtype=np.int64); t=np.zeros(N,dtype=np.int64)
    for l in plaq[0]: t^=((idx>>l)&1)
    q=1.0-2.0*t.astype(np.float64); del t, idx
    p2=phi*phi; Z=float(p2.sum()); mq=float((p2*q).sum())/Z
    var=float((p2*q*q).sum())/Z-mq*mq
    qt=q-mq; nrm=float((p2*phi*phi).sum()); ov=float((p2*phi*qt).sum())
    qperp=qt-(ov/nrm)*phi
    def Ttil(f): return Tfull(phi*f)/np.where(np.abs(phi)>1e-300,phi,1.0)
    u=qperp.copy(); cs=[]
    for tt in range(0,TMAX+1):
        cs.append(float((p2*qperp*u).sum()))
        if tt<TMAX: u=Ttil(u)/lam0
    cs=np.array(cs)
    cinf=float(np.mean(cs[TMAX-2:TMAX+1]))
    P("  beta=%.3f  Var=%.10e  <q>=%.12f  c(0)=%.6e  c_inf=%.6e  c(1)=%.6e"%(
        beta,var,mq,cs[0],cinf,cs[1]))
    P("     t : c(t)-c_inf            ratio to prev")
    prev=None
    for tt in range(1,TMAX+1):
        d=cs[tt]-cinf
        if prev is not None and d>0 and prev>0:
            P("     %-2d: %-22.8e  %.8f   => rate %.6f"%(tt,d,d/prev,-np.log(d/prev)))
        else:
            P("     %-2d: %-22.8e"%(tt,d))
        prev=d
    P("  elapsed %.0fs"%(time.time()-ts))
    del Fh, Mf, phi, p2, q, qt, qperp, u
    return var,cinf,cs
for beta in (0.75,):
    run(beta)
OUT.close()
