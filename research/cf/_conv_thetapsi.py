import numpy as np, io, sys, time
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_conv_thetapsi.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
t0=time.time()
P("dimcheck (CLAUDE.md 7.7): continuous SU(2), d_s=2, L=1 -> NL=2, plaq=1, tp=2 => 2+1D (NOT 4D)")
P("  UNIFORM (theta0,theta1,psi) grid, smooth measure => midpoint rule is O(h^2)")
P("  n^3 points, n=4,6,8 ; N_w=500 (same kernel noise) ; check m convergence")
P("EST PEAK: ~0.9 GB")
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
beta=1.0; NW=500
W=rand_su2(NW); WI=qc(W)
P("")
P("%-5s %-6s %-16s %-16s %-14s %-14s"%("n","N","lambda0","lambda1","ratio","m"))
res=[]
for n in (4,6,8):
    th=(np.arange(n)+0.5)*np.pi/n
    ps=(np.arange(n)+0.5)*np.pi/n
    wt=2.0/np.pi*np.sin(th)**2*(np.pi/n)      # measure (2/pi) sin^2 theta dtheta
    wp=0.5*np.sin(ps)*(np.pi/n)               # measure (1/2) sin psi dpsi
    pts=[]; wts=[]
    for i0 in range(n):
        for i1 in range(n):
            for ip in range(n):
                pts.append((th[i0],th[i1],ps[ip])); wts.append(wt[i0]*wt[i1]*wp[ip])
    pts=np.array(pts); wts=np.array(wts); wts=wts/wts.sum()
    NP=len(pts)
    U0=np.array([[np.cos(p[0]),0,0,np.sin(p[0])] for p in pts])
    U1=np.array([[np.cos(p[1]),np.sin(p[1])*np.sin(p[2]),0,np.sin(p[1])*np.cos(p[2])] for p in pts])
    V0c=qc(U0); V1c=qc(U1)
    a=2*U0[:,0]; b=2*U1[:,0]; c=retr(qm(U0,U1))
    com=rc(a,b,c); S=1.0-com/2.0
    B0=np.array([qm(qm(W,U0[i]),WI) for i in range(NP)])
    B1=np.array([qm(qm(W,U1[i]),WI) for i in range(NP)])
    K=np.zeros((NP,NP))
    for i in range(NP):
        D0=qm(B0[i][:,None,:],V0c[None,:,:]); D1=qm(B1[i][:,None,:],V1c[None,:,:])
        K[i,:]=np.mean(np.exp(beta*(retr(D0)+retr(D1))),axis=0)
    K=0.5*(K+K.T)
    Mf=np.exp(-beta/2.0*S); sw=np.sqrt(wts)
    At=sw[:,None]*Mf[:,None]*K*Mf[None,:]*sw[None,:]; At=0.5*(At+At.T)
    ev=np.linalg.eigvalsh(At)[::-1]
    l0,l1=float(ev[0]),float(ev[1]); m=-np.log(l1/l0)
    P("%-5d %-6d %-16.8e %-16.8e %-14.8f %-14.8f"%(n,NP,l0,l1,l1/l0,m))
    res.append((n,m))
P("")
if len(res)==3:
    (n1,m1),(n2,m2),(n3,m3)=res
    r21=(m2-m1)/(1.0/n1**2-1.0/n2**2); i21=m2-r21/n2**2
    r32=(m3-m2)/(1.0/n2**2-1.0/n3**2); i32=m3-r32/n3**2
    P("  Richardson (m = m_inf + c/n^2):")
    P("     from n=%d,%d : m_inf = %.8f  (c = %.6f)"%(n1,n2,i21,r21))
    P("     from n=%d,%d : m_inf = %.8f  (c = %.6f)"%(n2,n3,i32,r32))
    P("     consistency: |diff| = %.6f"%(abs(i21-i32)))
P("")
P("  total %.0fs"%(time.time()-t0))
OUT.close()
