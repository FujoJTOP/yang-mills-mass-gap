import numpy as np, io, sys, time
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_S2_blocks.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
t0=time.time()
P("dimcheck (CLAUDE.md 7.7): continuous SU(2), d_s=2, L=1 -> NL=2, plaq=1, tp=2 => 2+1D (NOT 4D)")
P("  S_2 BLOCK DIAGONALIZATION: top eigenvalue of Atilde on the even (+) and odd (-) sectors")
P("  P: (a,b,c) -> (b,a,c)  [swap theta_0 <-> theta_1]")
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
key={}
for i,p in enumerate(pts): key[(round(p[0],12),round(p[1],12),round(p[2],12))]=i
perm=np.array([key[(round(p[1],12),round(p[0],12),round(p[2],12))] for p in pts])
P("  P is an involution: %s"%bool(np.all(perm==perm[::-1][::-1]))) # trivial sanity; check below
P("  P involution check (P[P[i]]==i): %s"%bool(np.all(perm[perm]==np.arange(NP))))
def rep(a,b,c):
    th0=np.arccos(np.clip(a/2,-1,1)); th1=np.arccos(np.clip(b/2,-1,1))
    s0=np.sin(th0); s1=np.sin(th1); den=s0*s1
    psi=0.0 if den<1e-9 else np.arccos(np.clip((np.cos(th0)*np.cos(th1)-c/2.0)/den,-1,1))
    return (np.array([np.cos(th0),0,0,s0]), np.array([np.cos(th1),s1*np.sin(psi),0,s1*np.cos(psi)]))
U0=np.array([rep(*p)[0] for p in pts]); U1=np.array([rep(*p)[1] for p in pts])
V0c=qc(U0); V1c=qc(U1)
a=2*U0[:,0]; b=2*U1[:,0]; c=retr(qm(U0,U1))
com=rc(a,b,c); S=1.0-com/2.0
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
Mf=np.exp(-beta/2.0*S); sw=np.sqrt(wts)
At=sw[:,None]*Mf[:,None]*K*Mf[None,:]*sw[None,:]; At=0.5*(At+At.T)
ev=np.linalg.eigvalsh(At)[::-1]
P("")
P("   full: lambda_0=%.8e lambda_1=%.8e lambda_2=%.8e"%(ev[0],ev[1],ev[2]))
P("   Atilde's asymmetry under P: max|A - PAP|/max|A| = %.6e"%(np.max(np.abs(At-At[np.ix_(perm,perm)]))/np.max(np.abs(At))))
# projectors
sgn=np.zeros(NP); sgn[perm==np.arange(NP)]=1.0   # +1 on fixed points
# build symmetric/antisymmetric basis vectors
E=np.zeros((NP,NP)); O=np.zeros((NP,NP))
colsE=[]; colsO=[]
for i in range(NP):
    j=perm[i]
    if i==j:
        colsE.append(i)
    elif i<j:
        colsE.append(i); 
        # we will handle pairs by (e_i+e_j)/sqrt2 and (e_i-e_j)/sqrt2
# simpler: build the two projectors explicitly and use eigh on the compressed
PE=np.zeros((NP,NP)); PO=np.zeros((NP,NP))
for i in range(NP):
    PE[i,i]=0.5; PE[i,perm[i]]+=0.5
    PO[i,i]=0.5; PO[i,perm[i]]-=0.5
# orthonormal bases via SVD
def basis(M):
    u,s,vt=np.linalg.svd(M)
    r=int(np.sum(s>1e-10))
    return u[:,:r]
BE=basis(PE); BO=basis(PO)
P("   dim even = %d ; dim odd = %d"%(BE.shape[1],BO.shape[1]))
for nm,B in (("EVEN",BE),("ODD",BO)):
    Ab=B.T@At@B
    evb=np.linalg.eigvalsh(Ab)[::-1]
    P("   %-5s block: top=%.8e  top/overall_lambda_0=%.6e"%(nm,evb[0],evb[0]/ev[0]))
P("")
P("  total %.0fs"%(time.time()-t0))
OUT.close()
