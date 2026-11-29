import numpy as np, io, sys, time
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_S2_noise_scaling.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
t0=time.time()
P("dimcheck (CLAUDE.md 7.7): continuous SU(2), d_s=2, L=1 -> NL=2, plaq=1, tp=2 => 2+1D (NOT 4D)")
P("  SCALING TEST: does ||[A,P]||/||A|| decrease like 1/sqrt(N_w) ?  (=> MC noise)")
P("EST PEAK: ~1.2 GB")
rng=np.random.default_rng(838)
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
n=6; nc=3
edges=np.linspace(-2,2,n+1); av=(edges[:-1]+edges[1:])/2; da=4.0/n
pts=[]; idx={}; wts=[]
for ia in range(n):
    for ib in range(n):
        a=av[ia]; b=av[ib]
        rad=np.sqrt(max((4-a*a)*(4-b*b),0))/2.0
        for ic in range(nc):
            c=a*b/2.0+rad*(2*(ic+0.5)/nc-1)
            idx[(ia,ib,ic)]=len(pts); pts.append((a,b,c)); wts.append(da*da*2*rad/nc)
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
def rc(a,b,c):
    a0=a/2.0; b0=b/2.0; A=1-a*a/4.0; B=1-b*b/4.0; x=a0*b0-c/2.0
    return 2.0*(c*c/4.0+2*a0*b0*x+a0*a0*B+b0*b0*A-A*B+x*x)
com=rc(a,b,c)
perm=np.array([idx[(ib,ia,ic)] for (ia,ib,ic) in [(x,y,z) for x in range(n) for y in range(n) for z in range(nc)]])
Pm=np.zeros((NP,NP)); Pm[np.arange(NP),perm]=1.0
# also build the reversed-c permutation as a control (should also be a symmetry? c -> c under swap, so no)
P("  grid %d ; swap permutation built"%NP)
beta=1.0
Mf=np.exp(-beta/2.0*(1-com/2.0))
P("")
P("%-10s %-18s %-14s %-14s"%("N_w","||[A,P]||/||A||","||K_sym||/||K||","time"))
prev=None
for NW in (200,800,3200,12800):
    W=rand_su2(NW); WI=qc(W)
    B0=np.array([qm(qm(W,U0[i]),WI) for i in range(NP)])
    B1=np.array([qm(qm(W,U1[i]),WI) for i in range(NP)])
    K=np.zeros((NP,NP))
    for i in range(NP):
        D0=qm(B0[i][:,None,:],V0c[None,:,:]); D1=qm(B1[i][:,None,:],V1c[None,:,:])
        K[i,:]=np.mean(np.exp(beta*(retr(D0)+retr(D1))),axis=0)
    A=(Mf[:,None]*K*Mf[None,:])*wts[None,:]
    r=float(np.linalg.norm(A@Pm-Pm@A)/np.linalg.norm(A))
    Ksym=0.5*(K+K[perm][:,perm])
    rk=float(np.linalg.norm(K-Ksym)/np.linalg.norm(K))
    P("%-10d %-18.6e %-14.6e %-14.0fs"%(NW,r,rk,time.time()-t0))
    if prev: P("           ratio to previous N_w (sqrt(4)=2 expected for noise): %.2f"%(prev/r))
    prev=r
P("")
P("  if the ratio is ~2 each time (N_w x4), the non-commutation is pure MC noise.")
OUT.close()
