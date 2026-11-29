import numpy as np, io, sys, time
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_theta_psi_grid.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
t0=time.time()
P("dimcheck (CLAUDE.md 7.7): continuous SU(2), d_s=2, L=1 -> NL=2, plaq=1, tp=2 => 2+1D (NOT 4D)")
P("EST PEAK: ~0.6 GB")
rng=np.random.default_rng(777)
def rand_su2(n):
    th=rng.uniform(0,np.pi,int(30*n)+50)
    th=th[np.sin(th)**2>rng.uniform(0,1,len(th))][:n]
    k=len(th); ph=2*np.pi*rng.random(k); ct=2*rng.random(k)-1; st=np.sqrt(1-ct**2)
    return np.stack([np.cos(th),np.sin(th)*st*np.cos(ph),np.sin(th)*st*np.sin(ph),np.sin(th)*ct],axis=1)
NW=1200
W=rand_su2(NW); WI=np.concatenate([W[:,0:1],-W[:,1:]],axis=1)
def qm(p,r):
    s=p[...,0]*r[...,0]-np.sum(p[...,1:]*r[...,1:],axis=-1)
    v=p[...,0:1]*r[...,1:]+r[...,0:1]*p[...,1:]+np.cross(p[...,1:],r[...,1:])
    return np.concatenate([s[...,None],v],axis=-1)
def qc(q): return np.concatenate([q[...,0:1],-q[...,1:]],axis=-1)
def retr(q): return 2*q[...,0]
nt=5; npssi=8
thv=(np.arange(nt)+0.5)*np.pi/nt; dth=np.pi/nt
psv=(np.arange(npssi)+0.5)*np.pi/npssi; dps=np.pi/npssi
Wt=(2/np.pi**2)*np.sin(thv)**2*dth          # measure for theta
Wp=(2/np.pi**2)*np.sin(psv)*dps             # measure for psi   (total normalisation checked below)
pts=[]; wts=[]
for i0,t0 in enumerate(thv):
    for i1,t1 in enumerate(thv):
        for ip,ps in enumerate(psv):
            pts.append((t0,t1,ps)); wts.append(np.sin(thv[i0])**2*dth*np.sin(thv[i1])**2*dth*np.sin(ps)*dps*(2/np.pi**2))
pts=np.array(pts); wts=np.array(wts); NP=len(pts)
P("  #points = %d ; sum w = %.8f (should be 1)"%(NP,wts.sum()))
wts=wts/wts.sum()
REP=[]
for (t0,t1,ps) in pts:
    U0=np.array([np.cos(t0),0,0,np.sin(t0)])
    U1=np.array([np.cos(t1),np.sin(t1)*np.sin(ps),0,np.sin(t1)*np.cos(ps)])
    REP.append((U0,U1))
U0=np.array([r[0] for r in REP]); U1=np.array([r[1] for r in REP])
V0c=qc(U0); V1c=qc(U1)
# ReTr[U0,U1] via the CF204 formula
a=2*U0[:,0]; b=2*U1[:,0]
# c = Re tr(U0 U1)
cq=qm(U0,U1); c=retr(cq)
def retr_comm(a,b,c):
    a0=a/2.0; b0=b/2.0; A=1-a*a/4.0; B=1-b*b/4.0; x=a0*b0-c/2.0
    return 2.0*(c*c/4.0+2*a0*b0*x+a0*a0*B+b0*b0*A-A*B+x*x)
com=retr_comm(a,b,c)
P("  grid range: ReTr[U0,U1] in [%.4f, %.4f] ; psi=0 row included: %s"%(com.min(),com.max(),bool((psv>0).all())))
P("  flat points (ReTr>1.99): %d / %d"%(int((com>1.99).sum()),NP))
P("")
B0=np.array([qm(qm(W,U0[i]),WI) for i in range(NP)])
B1=np.array([qm(qm(W,U1[i]),WI) for i in range(NP)])
P("  precompute done %.0fs"%(time.time()-t0))
P("")
P("%-6s %-14s %-14s %-14s %-10s"%("beta","lambda0","mu_eps","ratio","m_phys"))
for beta in (1.0,2.0,4.0,8.0):
    K=np.zeros((NP,NP))
    for i in range(NP):
        D0=qm(B0[i][:,None,:],V0c[None,:,:]); D1=qm(B1[i][:,None,:],V1c[None,:,:])
        K[i,:]=np.mean(np.exp(beta*(retr(D0)+retr(D1))),axis=0)
    Mf=np.exp(-beta/2.0*(1-com/2.0))
    A=(Mf[:,None]*K*Mf[None,:])*wts[None,:]
    # centre symmetry D_{-1}: (a,b,c)->(-a,-b,c) <=> theta -> pi-theta, psi -> pi-psi (check numerically)
    key=np.round(np.stack([a,b,c],axis=1),8)
    perm=np.zeros(NP,dtype=np.int64)
    tgt=np.stack([-a,-b,c],axis=1)
    for i in range(NP):
        perm[i]=int(np.argmin(np.abs(key-tgt[i]).sum(axis=1)))
    Pm=np.zeros((NP,NP)); Pm[np.arange(NP),perm]=1.0
    def top(P):
        Z=P@A@P; return float(np.linalg.eigvals(Z).real.max())
    l0=top(0.5*(np.eye(NP)+Pm)); l1=top(0.5*(np.eye(NP)-Pm))
    P("%-6.2f %-14.8e %-14.8e %-14.8e %-10.6f"%(beta,l0,l1,l1/l0,-np.log(l1/l0)))
P("")
P("  total %.0fs"%(time.time()-t0))
OUT.close()

