import numpy as np, io, sys, time
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_nystrom_su2.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
t0=time.time()
P("dimcheck (CLAUDE.md 7.7): continuous SU(2), d_s=2, L=1 -> NL_space=2, plaq=1, tp=2 => 2+1D (NOT 4D)")
P("EST PEAK: ~0.4 GB")
rng=np.random.default_rng(99)
def rand_su2(n):
    th=rng.uniform(0,np.pi,int(30*n)+50)
    th=th[np.sin(th)**2>rng.uniform(0,1,len(th))][:n]
    k=len(th); ph=2*np.pi*rng.random(k); ct=2*rng.random(k)-1; st=np.sqrt(1-ct**2)
    return np.stack([np.cos(th),np.sin(th)*st*np.cos(ph),np.sin(th)*st*np.sin(ph),np.sin(th)*ct],axis=1)
NW=8000
W=rand_su2(NW); WI=np.concatenate([W[:,0:1],-W[:,1:]],axis=1)
def qm(p,r):
    s=p[...,0]*r[...,0]-np.sum(p[...,1:]*r[...,1:],axis=-1)
    v=p[...,0:1]*r[...,1:]+r[...,0:1]*p[...,1:]+np.cross(p[...,1:],r[...,1:])
    return np.concatenate([s[...,None],v],axis=-1)
def qc(q): return np.concatenate([q[...,0:1],-q[...,1:]],axis=-1)
def retr(q): return 2*q[...,0]
# --- grid on D ---
n=6; nc=4
av=np.linspace(-2,2,n+1); av=(av[:-1]+av[1:])/2; da=4.0/n
bv=av.copy(); db=da
pts=[]; wts=[]
for a in av:
    for b in bv:
        rad=np.sqrt(max((4-a*a)*(4-b*b),0))/2.0
        if rad<=1e-12:
            cs=[a*b/2.0]; wc=2*rad
        else:
            cs=[a*b/2.0+rad*(2*(k+0.5)/nc-1) for k in range(nc)]; wc=2*rad/nc
        for c in cs:
            pts.append((a,b,c)); wts.append(da*db*wc/(4*np.pi**2))
pts=np.array(pts); wts=np.array(wts); NP=len(pts)
P("  #Nystrom points = %d ; sum of weights = %.8f (should be 1)"%(NP,wts.sum()))
# --- representatives ---
def rep(a,b,c):
    th0=np.arccos(np.clip(a/2,-1,1)); th1=np.arccos(np.clip(b/2,-1,1))
    s0=np.sin(th0); s1=np.sin(th1)
    den=s0*s1
    if den<1e-9:
        psi=0.0
    else:
        cs=(np.cos(th0)*np.cos(th1)-c/2.0)/den
        psi=np.arccos(np.clip(cs,-1,1))
    U0=np.array([np.cos(th0),0,0,s0])
    U1=np.array([np.cos(th1),s1*np.sin(psi),0,s1*np.cos(psi)])
    return U0,U1
# --- M_f on the grid (CF204 formula) ---
def retr_comm(a,b,c):
    a0=a/2.0; b0=b/2.0; A=1-a*a/4.0; B=1-b*b/4.0; x=a0*b0-c/2.0
    return 2.0*(c*c/4.0+2*a0*b0*x+a0*a0*B+b0*b0*A-A*B+x*x)
com=np.array([retr_comm(*p) for p in pts])
P("  ReTr[U0,U1] on grid: [%.6f, %.6f]"%(com.min(),com.max()))
REP=[rep(*p) for p in pts]
def Kmat(beta):
    K=np.zeros((NP,NP))
    for i in range(NP):
        U0,U1=REP[i]
        A0=qm(W,U0); A1=qm(W,U1)
        B0=qm(A0,WI); B1=qm(A1,WI)
        for j in range(NP):
            V0,V1=REP[j]
            D0=qm(B0,qc(V0)); D1=qm(B1,qc(V1))
            K[i,j]=float(np.mean(np.exp(beta*(retr(D0)+retr(D1)))))
    return K
P("")
P("%-6s %-14s %-14s %-14s %-10s %-12s"%("beta","lambda0","mu_eps","ratio","m_phys","time"))
for beta in (0.25,0.5,1.0,2.0):
    K=Kmat(beta)
    Mf=np.exp(-beta/2.0*(1-com/2.0))
    A=np.diag(Mf)@K@np.diag(Mf)@np.diag(wts)
    A=0.5*(A+A.T) if False else A
    # parity in (a,b) -> (-a,-b)
    perm=-np.ones(NP,dtype=np.int64)
    for i,(a,b,c) in enumerate(pts):
        d=np.abs(pts-np.array([-a,-b,c])).sum(axis=1)
        perm[i]=int(np.argmin(d))
    Pm=np.zeros((NP,NP)); Pm[np.arange(NP),perm]=1.0
    Pp=0.5*(np.eye(NP)+Pm); Pmd=0.5*(np.eye(NP)-Pm)
    def tt(P): 
        Z=P@A@P
        return float(np.linalg.eigvals(Z).real.max())
    l0=tt(Pp); l1=tt(Pmd)
    P("%-6.2f %-14.8e %-14.8e %-14.8e %-10.6f %-12.0fs"%(beta,l0,l1,l1/l0,-np.log(l1/l0),time.time()-t0))
OUT.close()
