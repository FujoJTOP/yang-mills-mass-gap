import numpy as np, io, sys, time
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_RR_mu1.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
t0=time.time()
P("dimcheck (CLAUDE.md 7.7): continuous SU(2), d_s=2, L=1 -> NL=2, plaq=1, tp=2 => 2+1D (NOT 4D)")
P("  Rayleigh-Ritz with f1=1, f2=S-<S>: compute the 2x2 matrix M and mu_1")
P("  rigorous chain (CF265): lambda_0 >= R(f1) ; lambda_1 <= mu_1 ; so m >= -ln(mu_1/R(f1))")
P("EST PEAK: ~1.0 GB")
rng=np.random.default_rng(777)
def rand_su2(n):
    th=np.arccos(2*rng.random(n)-1)
    ph=2*np.pi*rng.random(n); ct=2*rng.random(n)-1; st=np.sqrt(1-ct**2)
    return np.stack([np.cos(th),np.sin(th)*st*np.cos(ph),np.sin(th)*st*np.sin(ph),np.sin(th)*ct],axis=1)
def qm(p,r):
    s=p[...,0]*r[...,0]-np.sum(p[...,1:]*r[...,1:],axis=-1)
    v=p[...,0:1]*r[...,1:]+r[...,0:1]*p[...,1:]+np.cross(p[...,1:],r[...,1:])
    return np.concatenate([s[...,None],v],axis=-1)
def qc(q): return np.concatenate([q[...,0:1],-q[...,1:]],axis=-1)
def retr(q): return 2*q[...,0]
def rc(a,b,c):
    a0=a/2.0; b0=b/2.0; A=1-a*a/4.0; B=1-b*b/4.0; x=a0*b0-c/2.0
    return 2.0*(c*c/4.0+2*a0*b0*x+a0*a0*B+b0*b0*A-A*B+x*x)
def sampleUV(n):
    t0v=np.arccos(2*rng.random(n)-1); t1v=np.arccos(2*rng.random(n)-1); psv=np.arccos(2*rng.random(n)-1)
    U0=np.stack([np.cos(t0v),np.zeros(n),np.zeros(n),np.sin(t0v)],axis=-1)
    U1=np.stack([np.cos(t1v),np.sin(t1v)*np.sin(psv),np.zeros(n),np.sin(t1v)*np.cos(psv)],axis=-1)
    return U0,U1
def Sact(U0,U1):
    a=2*U0[...,0]; b=2*U1[...,0]; c=retr(qm(U0,U1))
    return 1.0-rc(a,b,c)/2.0
N=40000; NW=200
P("  N=%d outer pairs, N_w=%d W-samples"% (N,NW))
U0,U1=sampleUV(N); V0,V1=sampleUV(N)
S_U=Sact(U0,U1); S_V=Sact(V0,V1)
wU=np.exp(-0.5*S_U); wV=np.exp(-0.5*S_V)   # beta=1 => M_f=e^{-beta S/2}
P("  <S> (Haar) = %.6f ; S range [%.4f, %.4f]"%(S_U.mean(),S_U.min(),S_U.max()))
Sbar=S_U.mean()
W=rand_su2(NW); WI=qc(W)
Vc0=qc(V0); Vc1=qc(V1)
BL=np.zeros((2,N)); BR=np.zeros((2,N))
BL[0]=wU; BR[0]=wV
BL[1]=wU*(S_U-Sbar); BR[1]=wV*(S_V-Sbar)
for beta in (1.0,):
    acc=np.zeros((N,NW))
    for (X,Y) in ((U0,V0),(U1,V1)):
        Ax=qm(qm(W[None,:,:],X[:,None,:]),WI[None,:,:])
        acc+=retr(qm(Ax,qc(Y)[:,None,:]))
    K=np.exp(beta*acc)              # (N,NW)
    # M_ij = < B_L[i](U) B_R[j](V) K(U,V) >
    M=np.zeros((2,2))
    for i in range(2):
        for j in range(2):
            M[i,j]=np.mean(BL[i]*BR[j]*np.mean(K,axis=1))
    # symmetrize (should be symmetric; MC noise makes it slightly asymmetric)
    Ms=0.5*(M+M.T)
    ev=np.linalg.eigvalsh(Ms)[::-1]
    P("")
    P("=== beta=%.2f : the 2x2 RR matrix ==="%beta)
    P("   M = [[%.8e, %.8e],[%.8e, %.8e]]"%(Ms[0,0],Ms[0,1],Ms[1,0],Ms[1,1]))
    P("   eigenvalues: mu_1 = %.8e ; mu_2 = %.8e"%(ev[0],ev[1]))
    R1=M[0,0]
    P("   R(f1)=M_11 = %.8e"%R1)
    P("   mu_1/R(f1) = %.6f   (must be < 1 for a positive m bound)"%(ev[0]/R1))
    m=-(np.log(ev[0]/R1))
    P("   RIGOROUS: m >= -ln(mu_1/R(f1)) = %.6f"%m)
    P("   compare: grid m (CF235) = 0.604715 ; CF245 = 0.589")
P("")
P("  total %.0fs"%(time.time()-t0))
OUT.close()
