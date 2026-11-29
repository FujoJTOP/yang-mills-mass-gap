import numpy as np, io, sys, time
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_gauge_invariant_v1.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
t0=time.time()
P("dimcheck (CLAUDE.md 7.7): continuous SU(2), d_s=2, L=1 -> NL=2, plaq=1, tp=2 => 2+1D (NOT 4D)")
P("  At L=1,d_s=2 the gauge-invariant functions depend only on c=Re tr(U0 U1).")
P("  TEST: is the first excited eigenvector v1 a function of c only? (R^2 of a poly fit in c)")
P("EST PEAK: ~0.8 GB")
rng=np.random.default_rng(4343)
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
def rc(a,b,c):
    a0=a/2.0; b0=b/2.0; A=1-a*a/4.0; B=1-b*b/4.0; x=a0*b0-c/2.0
    return 2.0*(c*c/4.0+2*a0*b0*x+a0*a0*B+b0*b0*A-A*B+x*x)
n=6; nc=3
edges=np.linspace(-2,2,n+1); av=(edges[:-1]+edges[1:])/2; da=4.0/n
pts=[]; wts=[]
for ia in range(n):
    for ib in range(n):
        a=av[ia]; b=av[ib]
        rad=np.sqrt(max((4-a*a)*(4-b*b),0))/2.0
        for ic in range(nc):
            c=a*b/2.0+rad*(2*(ic+0.5)/nc-1)
            pts.append((a,b,c)); wts.append(da*da*2*rad/nc)
pts=np.array(pts); wts=np.array(wts)*(1/(4*np.pi**2)); wts=wts/wts.sum()
NP=len(pts)
def rep(a,b,c):
    th0=np.arccos(np.clip(a/2,-1,1)); th1=np.arccos(np.clip(b/2,-1,1))
    s0=np.sin(th0); s1=np.sin(th1); den=s0*s1
    psi=0.0 if den<1e-9 else np.arccos(np.clip((np.cos(th0)*np.cos(th1)-c/2.0)/den,-1,1))
    return (np.array([np.cos(th0),0,0,s0]), np.array([np.cos(th1),s1*np.sin(psi),0,s1*np.cos(psi)]))
U0=np.array([rep(*p)[0] for p in pts]); U1=np.array([rep(*p)[1] for p in pts])
V0c=qc(U0); V1c=qc(U1)
a=2*U0[:,0]; b=2*U1[:,0]; c=retr(qm(U0,U1))
com=rc(a,b,c); S=1.0-com/2.0
NW=2000
W=rand_su2(NW); WI=qc(W)
B0=np.array([qm(qm(W,U0[i]),WI) for i in range(NP)])
B1=np.array([qm(qm(W,U1[i]),WI) for i in range(NP)])
beta=1.0
K=np.zeros((NP,NP))
for i in range(NP):
    D0=qm(B0[i][:,None,:],V0c[None,:,:]); D1=qm(B1[i][:,None,:],V1c[None,:,:])
    K[i,:]=np.mean(np.exp(beta*(retr(D0)+retr(D1))),axis=0)
K=0.5*(K+K.T)
Mf=np.exp(-beta/2.0*S); sw=np.sqrt(wts)
At=sw[:,None]*Mf[:,None]*K*Mf[None,:]*sw[None,:]; At=0.5*(At+At.T)
ev,Uv=np.linalg.eigh(At); o=np.argsort(ev)[::-1]; ev=ev[o]; Uv=Uv[:,o]
P("")
P("   lambda_0=%.8e lambda_1=%.8e lambda_2=%.8e"%(ev[0],ev[1],ev[2]))
# gauge-invariant basis: polynomials in c up to degree D
cg=c  # Re tr(U0 U1) = c
for D in (2,4,6,10):
    Bs=np.stack([cg**k for k in range(D+1)],axis=1)   # (NP, D+1)
    # weight by wts
    Wm=Bs*wts[:,None]
    coef,res,_,_=np.linalg.lstsq(Wm,Uv[:,1],rcond=None)
    pred=Bs@coef
    ss_res=float(np.sum(wts*(Uv[:,1]-pred)**2)); ss_tot=float(np.sum(wts*Uv[:,1]**2))
    P("   deg %2d : R^2(v1) = %.6f"%(D,1-ss_res/ss_tot))
P("")
P("   => if R^2 -> 1, v1 is a function of c only => the physical (gauge-invariant) gap EQUALS the full gap at L=1.")
P("  total %.0fs"%(time.time()-t0))
OUT.close()
