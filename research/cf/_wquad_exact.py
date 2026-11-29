import numpy as np, io, sys, time
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_wquad_exact.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
t0=time.time()
P("dimcheck (CLAUDE.md 7.7): continuous SU(2), d_s=2, L=1 -> NL=2, plaq=1, tp=2 => 2+1D (NOT 4D)")
P("  DETERMINISTIC w-quadrature (stratified in cos(alpha), theta, phi) instead of MC")
P("  => removes the N_w systematic (CF284). Test at L=1 against the MC value m=0.5937")
P("EST PEAK: ~0.8 GB")
rng=np.random.default_rng(4343)
def qm(p,r):
    s=p[...,0]*r[...,0]-np.sum(p[...,1:]*r[...,1:],axis=-1)
    v=p[...,0:1]*r[...,1:]+r[...,0:1]*p[...,1:]+np.cross(p[...,1:],r[...,1:])
    return np.concatenate([s[...,None],v],axis=-1)
def qc(q): return np.concatenate([q[...,0:1],-q[...,1:]],axis=-1)
def retr(q): return 2*q[...,0]
def rc(a,b,c):
    a0=a/2.0; b0=b/2.0; A=1-a*a/4.0; B=1-b*b/4.0; x=a0*b0-c/2.0
    return 2.0*(c*c/4.0+2*a0*b0*x+a0*a0*B+b0*b0*A-A*B+x*x)
# deterministic SU(2) quadrature for w: uniform in cos(alpha) (Haar in alpha), theta, phi
def quad_su2(na,nt,np_):
    ca=(np.arange(na)+0.5)*2.0/na-1.0                 # cos alpha uniform
    al=np.arccos(ca)
    th=(np.arange(nt)+0.5)*np.pi/nt
    ph=(np.arange(np_)+0.5)*2*np.pi/np_
    A,T,PH=np.meshgrid(al,th,ph,indexing='ij')
    sa=np.sin(A); st=np.sin(T)
    W=np.stack([np.cos(A), sa*st*np.cos(PH), sa*st*np.sin(PH), sa*np.cos(T)],axis=-1).reshape(-1,4)
    wgt=np.full(W.shape[0],1.0/W.shape[0])
    return W,wgt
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
NP=len(pts); P("  outer grid %d points"%NP)
def rep(a,b,c):
    th0=np.arccos(np.clip(a/2,-1,1)); th1=np.arccos(np.clip(b/2,-1,1))
    s0=np.sin(th0); s1=np.sin(th1); den=s0*s1
    psi=0.0 if den<1e-9 else np.arccos(np.clip((np.cos(th0)*np.cos(th1)-c/2.0)/den,-1,1))
    return (np.array([np.cos(th0),0,0,s0]), np.array([np.cos(th1),s1*np.sin(psi),0,s1*np.cos(psi)]))
U0=np.array([rep(*p)[0] for p in pts]); U1=np.array([rep(*p)[1] for p in pts])
V0c=qc(U0); V1c=qc(U1)
a=2*U0[:,0]; b=2*U1[:,0]; c=retr(qm(U0,U1))
com=rc(a,b,c); S=1.0-com/2.0
beta=1.0
sw=np.sqrt(wts)
P("")
P("%-14s %-6s %-14s %-14s %-12s"%("quad (na,nt,nph)","NW","lambda0","lambda1","m"))
for (na,nt,np_) in ((6,6,8),(8,8,12),(10,10,16),(12,12,20)):
    W,wgt=quad_su2(na,nt,np_)
    NW_=W.shape[0]
    WI=qc(W)
    K=np.zeros((NP,NP))
    for i in range(NP):
        D0=qm(qm(W,U0[i]),WI); D1=qm(qm(W,U1[i]),WI)
        acc=retr(qm(D0[:,None,:],V0c[None,:,:]))+retr(qm(D1[:,None,:],V1c[None,:,:]))
        K[i,:]=wgt@np.exp(beta*acc)
    K=0.5*(K+K.T)
    Mf=np.exp(-beta/2.0*S)
    At=sw[:,None]*Mf[:,None]*K*Mf[None,:]*sw[None,:]; At=0.5*(At+At.T)
    ev=np.linalg.eigvalsh(At)[::-1]
    P("%-14s %-6d %-14.8f %-14.8f %-12.6f"%("(%d,%d,%d)"%(na,nt,np_),NW_,ev[0],ev[1],-np.log(ev[1]/ev[0])))
P("")
P("  MC reference (N_w=2000): lambda_0=1.32975075 lambda_1=0.73836787 m=0.588305")
P("  total %.0fs"%(time.time()-t0))
OUT.close()
