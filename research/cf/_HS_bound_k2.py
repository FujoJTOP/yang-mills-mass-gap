import numpy as np, io, sys, time
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_HS_bound_k2.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
t0=time.time()
P("dimcheck (CLAUDE.md 7.7): continuous SU(2), d_s=2, L=1 -> NL=2, plaq=1, tp=2 => 2+1D (NOT 4D)")
P("  k=2 (CF229 product measure): (2/pi)sin^2 t0 dt0 (2/pi)sin^2 t1 dt1 (sin psi/2) dpsi")
P("EST PEAK: ~0.8 GB")
rng=np.random.default_rng(515)
def qm(p,r):
    s=p[...,0]*r[...,0]-np.sum(p[...,1:]*r[...,1:],axis=-1)
    v=p[...,0:1]*r[...,1:]+r[...,0:1]*p[...,1:]+np.cross(p[...,1:],r[...,1:])
    return np.concatenate([s[...,None],v],axis=-1)
def qc(q): return np.concatenate([q[...,0:1],-q[...,1:]],axis=-1)
def retr(q): return 2*q[...,0]
def rand_su2(n):
    th=rng.uniform(0,np.pi,int(30*n)+50)
    th=th[np.sin(th)**2>rng.uniform(0,1,len(th))][:n]
    k=len(th); ph=2*np.pi*rng.random(k); ct=2*rng.random(k)-1; st=np.sqrt(1-ct**2)
    return np.stack([np.cos(th),np.sin(th)*st*np.cos(ph),np.sin(th)*st*np.sin(ph),np.sin(th)*ct],axis=1)
def sample(n):   # sample (theta0,theta1,psi) with the product measure
    t0=np.arccos(2*rng.random(n)-1)      # (2/pi) sin^2 density
    t1=np.arccos(2*rng.random(n)-1)
    ps=np.arccos(2*rng.random(n)-1)      # (1/2) sin psi
    return t0,t1,ps
def Uof(t0,t1,ps):
    U0=np.stack([np.cos(t0),np.zeros_like(t0),np.zeros_like(t0),np.sin(t0)],axis=-1)
    U1=np.stack([np.cos(t1),np.sin(t1)*np.sin(ps),np.zeros_like(t0),np.sin(t1)*np.cos(ps)],axis=-1)
    return U0,U1
def S1(t0,t1,ps):
    U0,U1=Uof(t0,t1,ps)
    c=retr(qm(U0,U1)); a=2*U0[:,0]; b=2*U1[:,0]
    a0=a/2;b0=b/2;A=1-a*a/4;B=1-b*b/4;x=a0*b0-c/2
    rc=2*(c*c/4+2*a0*b0*x+a0*a0*B+b0*b0*A-A*B+x*x)
    return 1.0-rc/2.0
def Kval(U0,U1,V0,V1,w,beta):
    acc=np.zeros((len(U0),len(w)))
    for (X,Y) in ((U0,V0),(U1,V1)):
        A=qm(qm(w,X[:,None,:]),qc(w))
        acc+=retr(qm(A,qc(Y)[:,None,:]))
    return np.mean(np.exp(beta*acc),axis=1)
N=20000; NW=200
w=rand_su2(NW)
P("  N=%d pairs ; N_w=%d"%(N,NW))
t0v,t1v,psv=sample(N); t0u,t1u,psu=sample(N)
U0,U1=Uof(t0v,t1v,psv); V0,V1=Uof(t0u,t1u,psu)
DU0,DU1=-U0,-U1
P("")
P("%-6s %-16s %-16s %-18s %-12s %-10s %-10s"%("beta","Mf(U)Mf(V)","R(1)","||T_eps||_HS","ratio","ln(ratio)","lambda0"))
for beta in (1.0,2.0):
    MfU=np.exp(-beta/2.0*S1(t0v,t1v,psv))
    MfV=np.exp(-beta/2.0*S1(t0u,t1u,psu))
    KV=Kval(U0,U1,V0,V1,w,beta)
    KDU=Kval(DU0,DU1,V0,V1,w,beta)
    wgt=MfU*MfV
    R1=float(np.mean(wgt*KV))
    sR=float(np.std(wgt*KV)/np.sqrt(N))
    HS2=0.25*float(np.mean((wgt*(KV-KDU))**2))
    HS=float(np.sqrt(HS2))
    P("%-6.2f %-16s %-16.8f %-18.8f %-12.6f %-10.6f %-10s"%(beta,"-",R1,HS,R1/HS,np.log(R1/HS),
        {1.0:"1.4005",2.0:"9.963"}[beta]))
    P("        (MC error on R(1): %.2e)"%sR)
P("")
P("  lambda_0 reference from CF210 (beta=1: 1.4005 ; beta=2: 9.963)")
P("  bound is m >= ln(R(1)/||T_eps||_HS) ; positive only if the ratio > 1")
P("  total %.0fs"%(time.time()-t0))
OUT.close()

