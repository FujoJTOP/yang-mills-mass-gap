import numpy as np, io, sys, time
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_beta_scaling_su2.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
t0=time.time()
P("dimcheck (CLAUDE.md 7.7): continuous SU(2), d_s=2, L=1 -> NL=2, plaq=1, tp=2 => 2+1D (NOT 4D)")
P("EST PEAK: ~0.5 GB")
rng=np.random.default_rng(2025)
def rand_su2(n):
    th=rng.uniform(0,np.pi,int(30*n)+50)
    th=th[np.sin(th)**2>rng.uniform(0,1,len(th))][:n]
    k=len(th); ph=2*np.pi*rng.random(k); ct=2*rng.random(k)-1; st=np.sqrt(1-ct**2)
    return np.stack([np.cos(th),np.sin(th)*st*np.cos(ph),np.sin(th)*st*np.sin(ph),np.sin(th)*ct],axis=1)
NW=1500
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
            pts.append((a,b,a*b/2.0+rad*(2*(k+0.5)/nc-1))); wts.append(da*da*wc)
pts=np.array(pts); wts=np.array(wts)*(1/(4*np.pi**2)); wts=wts/wts.sum()
NP=len(pts)
P("  (a,b,c) grid: %d points ; sum w = %.10f"%(NP,wts.sum()))
def rep(a,b,c):
    th0=np.arccos(np.clip(a/2,-1,1)); th1=np.arccos(np.clip(b/2,-1,1))
    s0=np.sin(th0); s1=np.sin(th1); den=s0*s1
    psi=0.0 if den<1e-9 else np.arccos(np.clip((np.cos(th0)*np.cos(th1)-c/2.0)/den,-1,1))
    return (np.array([np.cos(th0),0,0,s0]), np.array([np.cos(th1),s1*np.sin(psi),0,s1*np.cos(psi)]))
REP=[rep(*p) for p in pts]
U0=np.array([r[0] for r in REP]); U1=np.array([r[1] for r in REP])
V0c=qc(U0); V1c=qc(U1)
a=2*U0[:,0]; b=2*U1[:,0]; c=retr(qm(U0,U1))
def rc(a,b,c):
    a0=a/2.0; b0=b/2.0; A=1-a*a/4.0; B=1-b*b/4.0; x=a0*b0-c/2.0
    return 2.0*(c*c/4.0+2*a0*b0*x+a0*a0*B+b0*b0*A-A*B+x*x)
com=rc(a,b,c)
B0=np.array([qm(qm(W,U0[i]),WI) for i in range(NP)])
B1=np.array([qm(qm(W,U1[i]),WI) for i in range(NP)])
P("  precompute %.0fs"%(time.time()-t0))
P("")
P("%-6s %-14s %-14s %-12s %-12s"%("beta","lambda0","mu_eps","m_phys","2T m"))
res=[]
for beta in (0.10,0.25,0.50,1.00,2.00):
    K=np.zeros((NP,NP))
    for i in range(NP):
        D0=qm(B0[i][:,None,:],V0c[None,:,:]); D1=qm(B1[i][:,None,:],V1c[None,:,:])
        K[i,:]=np.mean(np.exp(beta*(retr(D0)+retr(D1))),axis=0)
    Mf=np.exp(-beta/2.0*(1-com/2.0))
    A=(Mf[:,None]*K*Mf[None,:])*wts[None,:]
    key=np.stack([a,b,c],axis=1); tgt=np.stack([-a,-b,c],axis=1)
    perm=np.array([int(np.argmin(np.abs(key-tgt[i]).sum(axis=1))) for i in range(NP)])
    Pm=np.zeros((NP,NP)); Pm[np.arange(NP),perm]=1.0
    def top(P):
        Z=P@A@P; return float(np.linalg.eigvals(Z).real.max())
    l0=top(0.5*(np.eye(NP)+Pm)); l1=top(0.5*(np.eye(NP)-Pm))
    m=-np.log(l1/l0); res.append((beta,m))
    ref={0.25:2.027953,0.5:1.304176,1.0:0.601381,2.0:0.112914}.get(beta,float('nan'))
    P("%-6.2f %-14.8e %-14.8e %-12.6f %-12.6f"%(beta,l0,l1,m,ref))
P("")
P("=== scaling fits ===")
R=[(b,m) for (b,m) in res]
bs=np.array([r[0] for r in R]); ms=np.array([r[1] for r in R])
# fit ln m = A - c beta
X=np.stack([np.ones_like(bs),-bs],axis=1)
coef,_,_,_=np.linalg.lstsq(X,np.log(ms),rcond=None)
pred=X@coef
P("  exponential fit  ln m = A - c*beta : A=%.6f  c=%.6f   max|resid|=%.3f"%(coef[0],coef[1],np.max(np.abs(pred-np.log(ms)))))
# fit ln m = A - k ln beta
X2=np.stack([np.ones_like(bs),-np.log(bs)],axis=1)
coef2,_,_,_=np.linalg.lstsq(X2,np.log(ms),rcond=None)
pred2=X2@coef2
P("  power-law fit    ln m = A - k ln beta: A=%.6f  k=%.6f   max|resid|=%.3f"%(coef2[0],coef2[1],np.max(np.abs(pred2-np.log(ms)))))
P("")
P("  point-by-point local exponent d ln m / d beta :")
for i in range(len(R)-1):
    P("     beta %.2f -> %.2f :  c_eff = %.4f"%(R[i][0],R[i+1][0],(np.log(R[i][1])-np.log(R[i+1][1]))/(R[i+1][0]-R[i][0])))
P("  point-by-point local power k_eff = -d ln m / d ln beta :")
for i in range(len(R)-1):
    P("     beta %.2f -> %.2f :  k_eff = %.4f"%(R[i][0],R[i+1][0],(np.log(R[i][1])-np.log(R[i+1][1]))/(np.log(R[i+1][0])-np.log(R[i][0]))))
P("")
P("  total %.0fs"%(time.time()-t0))
OUT.close()
