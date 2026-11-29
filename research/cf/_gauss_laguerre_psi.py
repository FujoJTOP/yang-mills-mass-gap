import numpy as np, io, sys, time
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_gauss_laguerre_psi.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
t0=time.time()
P("dimcheck (CLAUDE.md 7.7): continuous SU(2), d_s=2, L=1 -> NL=2, plaq=1, tp=2 => 2+1D (NOT 4D)")
P("EST PEAK: ~0.8 GB")
P("  GAUSS-LAGUERRE psi-quadrature in the scaled variable t = beta*A(theta)*psi^2")
P("  (exact for the Gaussian factor: int e^{-beta A psi^2}(psi/2) dpsi = 1/(4 beta A))")
rng=np.random.default_rng(4321)
def rand_su2(n):
    th=rng.uniform(0,np.pi,int(30*n)+50)
    th=th[np.sin(th)**2>rng.uniform(0,1,len(th))][:n]
    k=len(th); ph=2*np.pi*rng.random(k); ct=2*rng.random(k)-1; st=np.sqrt(1-ct**2)
    return np.stack([np.cos(th),np.sin(th)*st*np.cos(ph),np.sin(th)*st*np.sin(ph),np.sin(th)*ct],axis=1)
NW=600
W=rand_su2(NW); WI=np.concatenate([W[:,0:1],-W[:,1:]],axis=1)
def qm(p,r):
    s=p[...,0]*r[...,0]-np.sum(p[...,1:]*r[...,1:],axis=-1)
    v=p[...,0:1]*r[...,1:]+r[...,0:1]*p[...,1:]+np.cross(p[...,1:],r[...,1:])
    return np.concatenate([s[...,None],v],axis=-1)
def qc(q): return np.concatenate([q[...,0:1],-q[...,1:]],axis=-1)
def retr(q): return 2*q[...,0]
def rc(a,b,c):
    a0=a/2.0; b0=b/2.0; A=1-a*a/4.0; B=1-b*b/4.0; x=a0*b0-c/2.0
    return 2.0*(c*c/4.0+2*a0*b0*x+a0*a0*B+b0*b0*A-A*B+x*x)
def S1(t0,t1,psi):
    U0=np.array([np.cos(t0),0,0,np.sin(t0)])
    U1=np.array([np.cos(t1),np.sin(t1)*np.sin(psi),0,np.sin(t1)*np.cos(psi)])
    return 1.0-rc(2*U0[0],2*U1[0],retr(qm(U0,U1)))/2.0
# Gauss-Laguerre nodes for int_0^inf e^{-t} f(t) dt
tLL,wLL=np.polynomial.laguerre.laggauss(10)
nt=6; npsi=10
thv=(np.arange(nt)+0.5)*np.pi/nt
def Ith(a,b): return (2/np.pi)*0.5*((b-a)-(np.sin(2*b)-np.sin(2*a))/2.0)
eth=np.concatenate([[0],(thv[:-1]+thv[1:])/2,[np.pi]])
wth=np.array([Ith(eth[j],eth[j+1]) for j in range(nt)])
# A(theta0,theta1) = S/psi^2 at small psi
pts=[]; wts=[]
for i0,t0_ in enumerate(thv):
    for i1,t1_ in enumerate(thv):
        Aw=max(S1(t0_,t1_,0.01)/0.01**2,1e-6)
        for j in range(npsi):
            ps=np.sqrt(tLL[j]/(Aw))     # note: beta enters below; A here is the beta-independent S coefficient
            pts.append((t0_,t1_,ps)); wts.append(wth[i0]*wth[i1]*wLL[j]*Aw/ (1.0))
pts=np.array(pts); wts=np.array(wts)
P("  #points = %d before beta scaling"%len(pts))
NP=len(pts)
U0=np.array([[np.cos(p[0]),0,0,np.sin(p[0])] for p in pts])
U1=np.array([[np.cos(p[1]),np.sin(p[1])*np.sin(p[2]),0,np.sin(p[1])*np.cos(p[2])] for p in pts])
V0c=qc(U0); V1c=qc(U1)
a=2*U0[:,0]; b=2*U1[:,0]; c=retr(qm(U0,U1))
com=rc(a,b,c)
Ssum=1.0-com/2.0
B0=np.array([qm(qm(W,U0[i]),WI) for i in range(NP)])
B1=np.array([qm(qm(W,U1[i]),WI) for i in range(NP)])
P("  precompute %.0fs"%(time.time()-t0))
P("")
P("  NOTE: the psi nodes above scale as 1/sqrt(A) with beta=1. For other beta the whole")
P("  quadrature should be recomputed with sqrt(t/(beta*A)); here we just verify at beta=1.")
P("")
P("%-6s %-16s %-16s %-14s %-10s"%("beta","lambda0","mu_eps","ratio","m_phys"))
beta=1.0
K=np.zeros((NP,NP))
for i in range(NP):
    D0=qm(B0[i][:,None,:],V0c[None,:,:]); D1=qm(B1[i][:,None,:],V1c[None,:,:])
    K[i,:]=np.mean(np.exp(beta*(retr(D0)+retr(D1))),axis=0)
Mf=np.exp(-beta/2.0*Ssum)
wts=wts/wts.sum()
A=(Mf[:,None]*K*Mf[None,:])*wts[None,:]
key=np.stack([a,b,c],axis=1); tgt=np.stack([-a,-b,c],axis=1)
perm=np.array([int(np.argmin(np.abs(key-tgt[i]).sum(axis=1))) for i in range(NP)])
Pm=np.zeros((NP,NP)); Pm[np.arange(NP),perm]=1.0
def top(P):
    Z=P@A@P; return float(np.linalg.eigvals(Z).real.max())
l0=top(0.5*(np.eye(NP)+Pm)); l1=top(0.5*(np.eye(NP)-Pm))
P("%-6.2f %-16.8e %-16.8e %-14.8e %-10.6f"%(beta,l0,l1,l1/l0,-np.log(l1/l0)))
P("")
P("  reference (CF210, nt=6, J=10 uniform psi grid) : m_phys(1) = 0.603407")
P("  total %.0fs"%(time.time()-t0))
OUT.close()
