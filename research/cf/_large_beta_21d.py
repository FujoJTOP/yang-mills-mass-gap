import numpy as np, io, sys, time
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_large_beta_21d.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
t0=time.time()
P("dimcheck (CLAUDE.md 7.7): continuous SU(2), d_s=2, L=1 -> NL=2, plaq=1, tp=2 => 2+1D (NOT 4D)")
P("  LARGE-BETA consistency test of CF304: 2+1D has no a(beta) => M should keep INCREASING")
P("  (if M plateaus or decreases, CF304's d_s-dependence claim is wrong)")
P("EST PEAK: ~0.8 GB")
def qm(p,r):
    s=p[...,0]*r[...,0]-np.sum(p[...,1:]*r[...,1:],axis=-1)
    v=p[...,0:1]*r[...,1:]+r[...,0:1]*p[...,1:]+np.cross(p[...,1:],r[...,1:])
    return np.concatenate([s[...,None],v],axis=-1)
def qc(q): return np.concatenate([q[...,0:1],-q[...,1:]],axis=-1)
def retr(q): return 2*q[...,0]
def rc(a,b,c):
    a0=a/2.0; b0=b/2.0; A=1-a*a/4.0; B=1-b*b/4.0; x=a0*b0-c/2.0
    return 2.0*(c*c/4.0+2*a0*b0*x+a0*a0*B+b0*b0*A-A*B+x*x)
def quad_su2(na,nt,np_):
    ca=(np.arange(na)+0.5)*2.0/na-1.0
    al=np.arccos(ca); th=(np.arange(nt)+0.5)*np.pi/nt; ph=(np.arange(np_)+0.5)*2*np.pi/np_
    A,T,PH=np.meshgrid(al,th,ph,indexing='ij')
    sa=np.sin(A); st=np.sin(T)
    W=np.stack([np.cos(A),sa*st*np.cos(PH),sa*st*np.sin(PH),sa*np.cos(T)],axis=-1).reshape(-1,4)
    return W,np.full(W.shape[0],1.0/W.shape[0])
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
sw=np.sqrt(wts)
W,wgt=quad_su2(8,8,12); WI=qc(W); NWq=W.shape[0]
P("")
P("%-8s %-16s %-16s %-12s %-12s"%("beta","lambda0","lambda1","m","M"))
for beta in (4.0,8.0,12.0,16.0,20.0):
    K=np.zeros((NP,NP))
    for k in range(NP):
        A0=qm(qm(W,U0[k]),WI); A1=qm(qm(W,U1[k]),WI)
        acc=retr(qm(A0[:,None,:],V0c[None,:,:]))+retr(qm(A1[:,None,:],V1c[None,:,:]))
        K[k,:]=wgt@np.exp(beta*acc)
    K=0.5*(K+K.T)
    Mf=np.exp(-beta/2.0*S)
    At=sw[:,None]*Mf[:,None]*K*Mf[None,:]*sw[None,:]; At=0.5*(At+At.T)
    ev=np.linalg.eigvalsh(At)[::-1]
    m=-np.log(ev[1]/ev[0])
    P("%-8.1f %-16.8e %-16.8e %-12.6e %-12.6f"%(beta,ev[0],ev[1],m,m*np.exp(2*np.pi**2/11*beta)))
P("")
P("  CF304 prediction: M increases (2+1D has no a(beta))")
P("  total %.0fs"%(time.time()-t0))
OUT.close()
