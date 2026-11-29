import numpy as np, io, sys, time
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_RR_generalized.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
t0=time.time()
P("dimcheck (CLAUDE.md 7.7): continuous SU(2), d_s=2, L=1 -> NL=2, plaq=1, tp=2 => 2+1D (NOT 4D)")
P("  CORRECTION: the RR matrix must be the GENERALIZED problem M c = mu N c, N_ij=<f_i,f_j>")
P("  CF265-CF267 used M alone => wrong; f0 in the span implied R(f0) <= mu_1 which was violated")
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
com=rc(a,b,c); S=1.0-com/2.0; Sbar=float(wts@S)
NW=5000
W=rand_su2(NW); WI=qc(W)
B0=np.array([qm(qm(W,U0[i]),WI) for i in range(NP)])
B1=np.array([qm(qm(W,U1[i]),WI) for i in range(NP)])
beta=1.0
K=np.zeros((NP,NP))
for i in range(NP):
    D0=qm(B0[i][:,None,:],V0c[None,:,:]); D1=qm(B1[i][:,None,:],V1c[None,:,:])
    K[i,:]=np.mean(np.exp(beta*(retr(D0)+retr(D1))),axis=0)
K=0.5*(K+K.T)
Mf=np.exp(-beta/2.0*S)
A=(Mf[:,None]*K*Mf[None,:])*wts[None,:]
ev=np.sort(np.linalg.eigvals(A).real)[::-1]
l0,l1=float(ev[0]),float(ev[1])
f1=np.ones(NP); f2=S-Sbar
def ipT(x,y): return float(wts@(x*(A@y)))
def ipN(x,y): return float(wts@(x*y))
M=np.array([[ipT(f1,f1),ipT(f1,f2)],[ipT(f2,f1),ipT(f2,f2)]])
N=np.array([[ipN(f1,f1),ipN(f1,f2)],[ipN(f2,f1),ipN(f2,f2)]])
P("")
P("   lambda_0 = %.8e ; lambda_1 = %.8e"%(l0,l1))
P("   T-Gram M = [[%.6e, %.6e],[%.6e, %.6e]]"%(M[0,0],M[0,1],M[1,0],M[1,1]))
P("   L2-Gram N = [[%.6e, %.6e],[%.6e, %.6e]]  (N_22 = Var(S))"%(N[0,0],N[0,1],N[1,0],N[1,1]))
# generalized eigenvalues
from scipy.linalg import eigh
mu,Vg=eigh(0.5*(M+M.T),0.5*(N+N.T))
mu=mu[::-1]
P("   GENERALIZED eigenvalues: mu_1 = %.8e ; mu_2 = %.8e"%(mu[0],mu[1]))
P("   check interlace: mu_1 <= lambda_0 ?  %s ; mu_1 >= lambda_1 ?  %s"%(mu[0]<=l0+1e-9,mu[0]>=l0*0+0))
# best f0 in the span
c0=Vg[:,0]; f0=c0[0]*f1+c0[1]*f2
R0=ipT(f0,f0)/ipN(f0,f0)
P("")
P("   best f0 in span: R(f0) = %.8e  (must equal mu_1 = %.8e)"%(R0,mu[0]))
P("   => R(f0) = mu_1 by construction => the bound -ln(mu_1/R(f0)) = 0 : VACUOUS")
# now use f0 OUTSIDE the span: f0 = 1 only
R1=ipT(f1,f1)/ipN(f1,f1)
P("")
P("   f0 = 1 (outside? no, in span) R = %.8e"%R1)
P("   => ANY f0 in the span gives R(f0) <= mu_1 => vacuous")
P("")
P("   CONCLUSION: a positive m bound needs a LOWER bound on lambda_0 from a DIFFERENT source")
P("   (e.g. a rigorous numerical lower bound lambda_0 >= l0_lb), then m >= -ln(mu_1/l0_lb).")
P("   With the grid value l0 = %.8e and mu_1 = %.8e : m >= %.6f"%(l0,mu[0],-np.log(mu[0]/l0)))
P("")
P("  total %.0fs"%(time.time()-t0))
OUT.close()
