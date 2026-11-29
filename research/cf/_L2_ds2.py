import numpy as np, io, sys, time
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_L2_ds2.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
t0=time.time()
P("dimcheck (CLAUDE.md 7.7): continuous SU(2) ; d_s=2, L=2 -> NL_space=d_s*L^d_s=8 ; plaq=C(2,2)*L^2=4 ; tp=8  => 2+1D (NOT 4D)")
P("  k = L^d_s*(d_s-1)+1 = 5 ; orbit dim = 3k-3 = 12   (CF225)")
P("EST PEAK: ~1.0 GB")
rng=np.random.default_rng(2029)
def qm(p,r):
    s=p[...,0]*r[...,0]-np.sum(p[...,1:]*r[...,1:],axis=-1)
    v=p[...,0:1]*r[...,1:]+r[...,0:1]*p[...,1:]+np.cross(p[...,1:],r[...,1:])
    return np.concatenate([s[...,None],v],axis=-1)
def qc(q): return np.concatenate([q[...,0:1],-q[...,1:]],axis=-1)
def retr(q): return 2*q[...,0]
I4=np.array([1.0,0,0,0])
def tgt(s,d):
    i,j=s%2,s//2
    return ((i+1)%2)+2*j if d==0 else i+2*((j+1)%2)
LINKS=[(s,d,tgt(s,d)) for d in range(2) for s in range(4)]
TREE={(0,0),(0,1),(1,1)}
FREE=[(s,d) for (s,d,t) in LINKS if (s,d) not in TREE]
def build(free):
    U={}
    for (s,d) in TREE: U[(s,d)]=I4
    for idx,(s,d) in enumerate(FREE): U[(s,d)]=free[idx]
    return U
def plaqs(U):
    out=[]
    for s in range(4):
        i,j=s%2,s//2; sup=tgt(s,1); sr=tgt(s,0)
        out.append(qm(qm(qm(U[(s,0)],U[(sr,1)]),qc(U[(sup,0)])),qc(U[(s,1)])))
    return out
P("  sanity: free=identity => ReTr P =" , [round(float(retr(p)),10) for p in plaqs(build(np.array([I4]*5)))])
NB=200; NW=120
BETAS=(1.0,2.0)
P("  base configs NB=%d (x4 centre images = %d points) ; N_w=%d"%(NB,4*NB,NW))
base=rng.standard_normal((NB,5,4)); base/=np.linalg.norm(base,axis=2,keepdims=True)
EPS=[(a,b) for a in (1.0,-1.0) for b in (1.0,-1.0)]
def eps_apply(free,e):
    g=free.copy()
    for idx,(s,d) in enumerate(FREE): g[idx]=e[d]*free[idx]
    return g
ALLF=[eps_apply(base[m],EPS[e]) for m in range(NB) for e in range(4)]   # index m*4+e
N=4*NB
Mf=np.zeros(N); SS=np.zeros(N)
for i in range(N):
    U=build(ALLF[i]); ps=plaqs(U)
    SS[i]=sum(1.0-retr(p)/2.0 for p in ps)
w=rng.standard_normal((NW,4,4)); w/=np.linalg.norm(w,axis=2,keepdims=True)
for BETA in BETAS:
    P("")
    P("=== beta = %.2f ==="%BETA)
    Mf=np.exp(-BETA/2.0*SS)
    K=np.zeros((N,N))
    Vlink={}
    for (s,d,t) in LINKS:
        Vlink[(s,d)]=np.array([build(ALLF[j])[(s,d)] for j in range(N)])
    for i in range(N):
        Ui=build(ALLF[i]); acc=np.zeros((NW,N))
        for (s,d,t) in LINKS:
            A=qm(qm(w[:,s,:],Ui[(s,d)][None,:]),qc(w[:,t,:]))
            acc+=retr(qm(A[:,None,:],qc(Vlink[(s,d)])[None,:,:]))
        K[i,:]=np.mean(np.exp(BETA*acc),axis=0)
    A=K*(Mf[:,None]*Mf[None,:])/N
    # exact sector projectors: D_e acts by permuting the 4 images inside each base block
    # index i = m*4+e ; the tau-th centre transformation maps e -> e xor tau
    def tau_idx(e,tau):
        a=int((EPS[e][0]<0)); b=int((EPS[e][1]<0)); return a^tau[0]+2*(b^tau[1]) if False else (a^tau[0])+2*(b^tau[1])
    def sector_top(eps):
        # projector P_eps = (1/4) sum_tau (-1)^{eps.tau} D_tau
        Z=np.zeros((N,N))
        for tau in [(0,0),(1,0),(0,1),(1,1)]:
            sgn=(-1.0)**((eps[0]*tau[0]+eps[1]*tau[1]))
            Dm=np.zeros((N,N))
            for m in range(NB):
                for e in range(4):
                    Dm[m*4+e, m*4+tau_idx(e,tau)]=1.0
            Z+=sgn*Dm
        Peps=Z/4.0
        M=Peps@A@Peps
        return float(np.linalg.eigvals(M).real.max())
    l00=sector_top((0,0))
    res={}
    for e in [(1,0),(0,1),(1,1)]:
        le=sector_top(e); res[e]=le
        P("   sector eps=%s : lambda = %.8e ; lambda/lambda_00 = %.8e ; m = %.8f"%(e,le,le/l00,-np.log(le/l00)))
    P("   lambda_00 = %.8e"%l00)
    mmin=min(-np.log(v/l00) for v in res.values())
    P("   ==> m_phys = %.8f   [%.0fs]"%(mmin,time.time()-t0))
P("")
P("  reference L=1 (k=2) : m(1)=0.603407 , m(2)=0.154657  (CF210)")
OUT.close()
