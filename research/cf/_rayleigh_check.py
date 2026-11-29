import numpy as np, io, sys, time
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_rayleigh_check.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
t0=time.time()
P("dimcheck (CLAUDE.md 7.7): continuous SU(2), d_s=2, L=1 -> NL=2, plaq=1, tp=2 => 2+1D (NOT 4D)")
P("  RESOLVE CF232 ?3: R(1)=<1,T1> must be <= lambda_0 (Rayleigh). CF232 got 1.599 vs lambda_0=1.4493.")
P("  compute R(1) two ways: (a) on the SAME grid as lambda_0,  (b) by direct MC with the exact product measure.")
P("EST PEAK: ~1.2 GB")
rng=np.random.default_rng(2024)
def rand_su2(n):
    th=rng.uniform(0,np.pi,int(30*n)+50)
    th=th[np.sin(th)**2>rng.uniform(0,1,len(th))][:n]
    k=len(th); ph=2*np.pi*rng.random(k); ct=2*rng.random(k)-1; st=np.sqrt(1-ct**2)
    return np.stack([np.cos(th),np.sin(th)*st*np.cos(ph),np.sin(th)*st*np.sin(ph),np.sin(th)*ct],axis=1)
def qm(p,r):
    s=p[...,0]*r[...,0]-np.sum(p[...,1:]*r[...,1:],axis=-1)
    v=p[...,0:1]*r[...,1:]+r[...,0:1]*p[...,1:]+np.cross(p[...,1:],r[...,1:])
    return np.concatenate([s[...,None],v],axis=-1)
def qc(q): return np.concatenate([q[...,0:1],-q[...,1:]],axis=-1)
def retr(q): return 2*q[...,0]
def Ith(a,b): return 0.5*((b-a)-(np.sin(2*b)-np.sin(2*a))/2.0)
def Ips(a,b): return np.cos(a)-np.cos(b)
def rc(a,b,c):
    a0=a/2.0; b0=b/2.0; A=1-a*a/4.0; B=1-b*b/4.0; x=a0*b0-c/2.0
    return 2.0*(c*c/4.0+2*a0*b0*x+a0*a0*B+b0*b0*A-A*B+x*x)
def Uof(t0_,t1_,ps):
    U0=np.stack([np.cos(t0_),np.zeros_like(t0_),np.zeros_like(t0_),np.sin(t0_)],axis=-1)
    U1=np.stack([np.cos(t1_),np.sin(t1_)*np.sin(ps),np.zeros_like(t0_),np.sin(t1_)*np.cos(ps)],axis=-1)
    return U0,U1
def S1(t0_,t1_,ps):
    U0,U1=Uof(t0_,t1_,ps)
    c=retr(qm(U0,U1)); a=2*U0[:,0]; b=2*U1[:,0]
    return 1.0-rc(a,b,c)/2.0
beta=1.0
# ---- (a) on the CF235 grid ----
nt=6; J=10; pw=3
thv=(np.arange(nt)+0.5)*np.pi/nt
eth=np.concatenate([[0.0],(thv[:-1]+thv[1:])/2.0,[np.pi]])
base=[(np.pi/2.0)*((j/J)**pw) for j in range(1,J+1)]
psv=np.array(sorted(set([b for b in base]+[np.pi-b for b in base])))
eps_=np.concatenate([[0.0],(psv[:-1]+psv[1:])/2.0,[np.pi]])
pts=[]; wts=[]
for i0 in range(nt):
    w0=Ith(eth[i0],eth[i0+1])
    for i1 in range(nt):
        w1=Ith(eth[i1],eth[i1+1])
        for ip in range(len(psv)):
            pts.append((thv[i0],thv[i1],psv[ip])); wts.append(w0*w1*Ips(eps_[ip],eps_[ip+1]))
pts=np.array(pts); wts=np.array(wts)*(2/np.pi**2); wts=wts/wts.sum()
NP=len(pts)
U0=np.array([[np.cos(p[0]),0,0,np.sin(p[0])] for p in pts])
U1=np.array([[np.cos(p[1]),np.sin(p[1])*np.sin(p[2]),0,np.sin(p[1])*np.cos(p[2])] for p in pts])
V0c=qc(U0); V1c=qc(U1)
Mf=np.exp(-beta/2.0*S1(U0[:,0]*0+np.arccos(np.clip(U0[:,0],-1,1)),np.arccos(np.clip(U1[:,0],-1,1)),
                                np.arccos(np.clip(U1[:,1]/np.maximum(np.sin(np.arccos(np.clip(U1[:,0],-1,1))),1e-12),-1,1))))
NW=300
W=rand_su2(NW); WI=qc(W)
B0=np.array([qm(qm(W,U0[i]),WI) for i in range(NP)])
B1=np.array([qm(qm(W,U1[i]),WI) for i in range(NP)])
K=np.zeros((NP,NP))
for i in range(NP):
    D0=qm(B0[i][:,None,:],V0c[None,:,:]); D1=qm(B1[i][:,None,:],V1c[None,:,:])
    K[i,:]=np.mean(np.exp(beta*(retr(D0)+retr(D1))),axis=0)
A=(Mf[:,None]*K*Mf[None,:])*wts[None,:]
ev=np.sort(np.linalg.eigvals(A).real)[::-1]
l0=float(ev[0]); l1=float(ev[1])
Rgrid=float(wts@(A@np.ones(NP)))
P("")
P("=== (a) on the 684-point grid (nt=%d, J=%d) ==="%(nt,J))
P("   lambda_0 = %.10f ; lambda_1 = %.10f"%(l0,l1))
P("   R(1) on the same grid  sum_i w_i (A 1)_i = %.10f"%Rgrid)
P("   ratio R/lambda_0 = %.6f   (must be <= 1)"%(Rgrid/l0))
# ---- (b) direct MC with the exact product measure ----
N=30000
t0v=np.arccos(2*rng.random(N)-1); t1v=np.arccos(2*rng.random(N)-1); psv_=np.arccos(2*rng.random(N)-1)
t0u=np.arccos(2*rng.random(N)-1); t1u=np.arccos(2*rng.random(N)-1); psu=np.arccos(2*rng.random(N)-1)
AU0,AU1=Uof(t0v,t1v,psv_); AV0,AV1=Uof(t0u,t1u,psu)
MfU=np.exp(-beta/2.0*S1(t0v,t1v,psv_)); MfV=np.exp(-beta/2.0*S1(t0u,t1u,psu))
KMC=np.zeros(N)
for l in range(2):
    X=AU0 if l==0 else AU1; Y=AV0 if l==0 else AV1
    acc=np.zeros((N,NW))
    Ax=qm(qm(W[None,:,:],X[:,None,:]),qc(W)[None,:,:])
    acc=retr(qm(Ax,qc(Y)[:,:,None] if False else qc(Y)[:,None,:]))
    KMC+=np.mean(np.exp(beta*acc),axis=1) if False else 0
acc=np.zeros((N,NW))
for (X,Y) in ((AU0,AV0),(AU1,AV1)):
    Ax=qm(qm(W[None,:,:],X[:,None,:]),qc(W)[None,:,:])
    acc+=retr(qm(Ax,qc(Y)[:,None,:]))
KMC=np.mean(np.exp(beta*acc),axis=1)
est=MfU*MfV*KMC
P("")
P("=== (b) direct MC, exact product measure (N=%d, N_w=%d) ==="%(N,NW))
P("   R(1) = %.10f +- %.2e"%(est.mean(),est.std()/np.sqrt(N)))
P("   ratio R/lambda_0 = %.6f   (must be <= 1)"%(est.mean()/l0))
P("")
P("  total %.0fs"%(time.time()-t0))
OUT.close()
