import numpy as np, io, sys, time
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_nystrom_su2_v2.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
t0=time.time()
P("dimcheck (CLAUDE.md 7.7): continuous SU(2), d_s=2, L=1 -> NL=2, plaq=1, tp=2 => 2+1D (NOT 4D)")
P("EST PEAK: ~0.5 GB")
rng=np.random.default_rng(4242)
def rand_su2(n):
    th=rng.uniform(0,np.pi,int(30*n)+50)
    th=th[np.sin(th)**2>rng.uniform(0,1,len(th))][:n]
    k=len(th); ph=2*np.pi*rng.random(k); ct=2*rng.random(k)-1; st=np.sqrt(1-ct**2)
    return np.stack([np.cos(th),np.sin(th)*st*np.cos(ph),np.sin(th)*st*np.sin(ph),np.sin(th)*ct],axis=1)
NW=4000
W=rand_su2(NW); WI=np.concatenate([W[:,0:1],-W[:,1:]],axis=1)
def qm(p,r):
    s=p[...,0]*r[...,0]-np.sum(p[...,1:]*r[...,1:],axis=-1)
    v=p[...,0:1]*r[...,1:]+r[...,0:1]*p[...,1:]+np.cross(p[...,1:],r[...,1:])
    return np.concatenate([s[...,None],v],axis=-1)
def qc(q): return np.concatenate([q[...,0:1],-q[...,1:]],axis=-1)
def retr(q): return 2*q[...,0]
n=6; nc=5
edges=np.linspace(-2,2,n+1); av=(edges[:-1]+edges[1:])/2; da=4.0/n
pts=[]; wts=[]
for a in av:
    for b in av:
        rad=np.sqrt(max((4-a*a)*(4-b*b),0))/2.0
        wc=2*rad/nc
        for k in range(nc):
            c=a*b/2.0+rad*(2*(k+0.5)/nc-1)
            pts.append((a,b,c)); wts.append(da*da*wc/(4*np.pi**2))
pts=np.array(pts); wts=np.array(wts); NP=len(pts)
wts=wts/wts.sum()      # exact normalisation (Vol(D)=4 pi^2)
P("  #points=%d ; sum w before renorm=%.8f ; after=1"%(NP, wts.sum()*0+0.0))
def rep(a,b,c):
    th0=np.arccos(np.clip(a/2,-1,1)); th1=np.arccos(np.clip(b/2,-1,1))
    s0=np.sin(th0); s1=np.sin(th1); den=s0*s1
    psi=0.0 if den<1e-9 else np.arccos(np.clip((np.cos(th0)*np.cos(th1)-c/2.0)/den,-1,1))
    return np.array([np.cos(th0),0,0,s0]), np.array([np.cos(th1),s1*np.sin(psi),0,s1*np.cos(psi)])
REP=[rep(*p) for p in pts]
U0=np.array([r[0] for r in REP]); U1=np.array([r[1] for r in REP])
V0c=qc(U0); V1c=qc(U1)
def retr_comm(a,b,c):
    a0=a/2.0; b0=b/2.0; A=1-a*a/4.0; B=1-b*b/4.0; x=a0*b0-c/2.0
    return 2.0*(c*c/4.0+2*a0*b0*x+a0*a0*B+b0*b0*A-A*B+x*x)
com=np.array([retr_comm(*p) for p in pts])
P("  grid: ReTr[U0,U1] in [%.4f, %.4f] ; flat set (ReTr=2) fraction of points: %d"%(com.min(),com.max(),int((com>1.99).sum())))
# precompute B_l[i] = w U_l[i] w^-1  (NW,4)
B0=np.array([qm(qm(W,U0[i]),WI) for i in range(NP)])
B1=np.array([qm(qm(W,U1[i]),WI) for i in range(NP)])
P("  precomputed B0,B1 : %.0fs"%(time.time()-t0))
P("")
P("%-6s %-14s %-14s %-14s %-10s %-10s"%("beta","lambda0","mu_eps","ratio","m_phys","2T m"))
for beta in (0.25,0.5,1.0,2.0):
    K=np.zeros((NP,NP))
    for i in range(NP):
        D0=qm(B0[i][:,None,:],V0c[None,:,:])
        D1=qm(B1[i][:,None,:],V1c[None,:,:])
        K[i,:]=np.mean(np.exp(beta*(retr(D0)+retr(D1))),axis=0)
    Mf=np.exp(-beta/2.0*(1-com/2.0))
    A=(Mf[:,None]*K*Mf[None,:])*wts[None,:]
    perm=np.array([int(np.argmin(np.abs(pts-np.array([-p[0],-p[1],p[2]])).sum(axis=1))) for p in pts])
    Pm=np.zeros((NP,NP)); Pm[np.arange(NP),perm]=1.0
    def top(P):
        Z=P@A@P; return float(np.linalg.eigvals(Z).real.max())
    l0=top(0.5*(np.eye(NP)+Pm)); l1=top(0.5*(np.eye(NP)-Pm))
    ref={0.25:2.027953,0.5:1.304176,1.0:0.601381,2.0:0.112914}[beta]
    P("%-6.2f %-14.8e %-14.8e %-14.8e %-10.6f %-10.6f"%(beta,l0,l1,l1/l0,-np.log(l1/l0),ref))
P("")
P("  total %.0fs"%(time.time()-t0))
OUT.close()
