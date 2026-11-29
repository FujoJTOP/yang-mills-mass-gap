import numpy as np, io, sys, time
from scipy.linalg import eigh
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_lambda_symmetric.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
t0=time.time()
P("dimcheck (CLAUDE.md 7.7): continuous SU(2), d_s=2, L=1 -> NL=2, plaq=1, tp=2 => 2+1D (NOT 4D)")
P("  CORRECT: Atilde = sqrt(w) M_f K sqrt(w) is REAL SYMMETRIC => eigh => lambda_0, lambda_1")
P("  Also: R(f) for f=1, f=S-<S> ; and the 2x2 GENERALIZED RR")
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
sw=np.sqrt(wts)
At=sw[:,None]*Mf[:,None]*K*Mf[None,:]*sw[None,:]
At=0.5*(At+At.T)
ev,U=np.linalg.eigh(At); o=np.argsort(ev)[::-1]; ev=ev[o]; U=U[:,o]
l0,l1,l2=float(ev[0]),float(ev[1]),float(ev[2])
P("")
P("   lambda_0 = %.10e"%l0)
P("   lambda_1 = %.10e"%l1)
P("   lambda_2 = %.10e"%l2)
P("   lambda_1/lambda_0 = %.8f"%(l1/l0))
P("   m = -ln(lambda_1/lambda_0) = %.8f"%(-np.log(l1/l0)))
P("   m_check  (anisotropy) = %.8f"%((l0-l1)/l0))
P("")
P("   top 6 / lambda_0: "+" ".join("%.8e"%(x/l0) for x in ev[:6]))
# R(f) for various f, in the L2 inner product with the w measure
def Rf(f):
    # <f,Tf> = sum_j w_j f_j (At (f/sw))_j  ; <f,f> = sum w f^2
    # At acts on p=sw*f ; <f,Tf> = p^T At p ; <f,f> = sum w f^2 = sum p^2
    p=sw*f
    return float(p@(At@p))/(p@p)
f1=np.ones(NP); f2=S-Sbar; f3=(com/2.0)-float(wts@(com/2.0))
for nm,f in (("1",f1),("S-<S>",f2),("Q-<Q>",f3)):
    P("   R(%-8s) = %.10e"% (nm,Rf(f)))
P("")
P("   NOTE: lambda_1 <= R(f) is FALSE in general. The correct min-max:")
P("   lambda_1 = max_{dim V=1} min_{f perp V} R(f)  =>  lambda_1 >= min_{f perp V} R(f)  (lower bound)")
P("   and the 2-dim RR interlacing: lambda_0 >= mu_1 >= lambda_1 >= mu_2 >= lambda_2")
M2=np.array([[Rf(f1),0.0],[0.0,Rf(f2)]]); N2=np.diag([1.0,1.0])
P("   (using orthonormalized f1,f2)")
q1=f1/np.sqrt(f1@(sw**2*f1)); q2=f2-np.dot(sw**2*f2,q1)*q1; q2=q2/np.sqrt(q2@(sw**2*q2))
M=np.array([[Rf(q1),0.0],[0.0,0.0]])
M[0,1]=M[1,0]=float((sw*q1)@(At@(sw*q2)))
M[1,1]=Rf(q2)
mue=eigh(M,np.eye(2),eigvals_only=True)[::-1]
P("   2x2 generalized RR: mu_1 = %.8e ; mu_2 = %.8e"%(mue[0],mue[1]))
P("   interlace check: lambda_0 >= mu_1 ? %s ; mu_1 >= lambda_1 ? %s ; lambda_1 >= mu_2 ? %s ; mu_2 >= lambda_2 ? %s"%(
   l0>=mue[0],mue[0]>=l1,l1>=mue[1],mue[1]>=l2))
P("")
P("  total %.0fs"%(time.time()-t0))
OUT.close()
