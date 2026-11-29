import numpy as np, io, sys, time
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_convergence_n.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
t0=time.time()
P("dimcheck (CLAUDE.md 7.7): continuous SU(2), d_s=2, L=1 -> NL=2, plaq=1, tp=2 => 2+1D (NOT 4D)")
P("  CONVERGENCE in the (a,b,c) quadrature order n: does m converge as n grows ?")
P("  n=6 (108 pts), n=10 (300), n=14 (588) ; N_w=500 (kernel noise is common to all)")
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
P("%-6s %-7s %-16s %-16s %-14s %-14s"%("n","N","lambda0","lambda1","ratio","m"))
res=[]
for n in (6,10,14):
    nc=3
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
    P("%-6d %-7d %-16.8e %-16.8e %-14.8f %-14.8f"%(n,NP,l0,l1,l1/l0,m))
    res.append((n,m))
P("")
P("  Richardson extrapolation (m = m_inf + c/n^2):")
(na,ma),(nb,mb),(ncc,mc)=res
a2=(mc-mb)/(1.0/nb**2-1.0/ncc**2); a1=mb-a2/nb**2
P("    m_inf (from n=10,14) = %.8f"%a1)
a2b=(mb-ma)/(1.0/na**2-1.0/nb**2); a1b=ma-a2b/na**2
P("    m_inf (from n=6,10)  = %.8f"%a1b)
P("")
P("  total %.0fs"%(time.time()-t0))
OUT.close()
