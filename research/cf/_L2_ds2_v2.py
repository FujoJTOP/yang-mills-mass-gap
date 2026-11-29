import numpy as np, io, sys, time
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_L2_ds2_v2.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
t0=time.time()
P("dimcheck (CLAUDE.md 7.7): continuous SU(2) ; d_s=2, L=2 -> NL_space=d_s*L^d_s=8 ; plaq=C(2,2)*L^2=4 ; tp=8 => 2+1D (NOT 4D)")
P("EST PEAK: ~1.0 GB")
P("  CORRECTED: no gauge fixing. All 8 links sampled from Haar; centre maps U_l -> eps_d U_l on ALL links.")
P("  (CF226 flipped only the 5 free links -> not a gauge transformation -> M_f was not invariant -> VOID.)")
rng=np.random.default_rng(3131)
def qm(p,r):
    s=p[...,0]*r[...,0]-np.sum(p[...,1:]*r[...,1:],axis=-1)
    v=p[...,0:1]*r[...,1:]+r[...,0:1]*p[...,1:]+np.cross(p[...,1:],r[...,1:])
    return np.concatenate([s[...,None],v],axis=-1)
def qc(q): return np.concatenate([q[...,0:1],-q[...,1:]],axis=-1)
def retr(q): return 2*q[...,0]
def tgt(s,d):
    i,j=s%2,s//2
    return ((i+1)%2)+2*j if d==0 else i+2*((j+1)%2)
LINKS=[(s,d,tgt(s,d)) for d in range(2) for s in range(4)]   # 8 links
IDX={(s,d):i for i,(s,d,t) in enumerate(LINKS)}
def plaqs(U):   # U shape (...,8,4) -> (...,4)
    out=[]
    for s in range(4):
        sup=tgt(s,1); sr=tgt(s,0)
        Pm=qm(qm(qm(U[...,IDX[(s,0)],:],U[...,IDX[(sr,1)],:]),
                 qc(U[...,IDX[(sup,0)],:])),qc(U[...,IDX[(s,1)],:]))
        out.append(retr(Pm))
    return np.stack(out,axis=-1)
EPS=[(1.0,1.0),(-1.0,1.0),(1.0,-1.0),(-1.0,-1.0)]
DIR=np.array([d for (s,d,t) in LINKS])
NB=150; NW=100
P("  NB=%d base x 4 centre images = %d points ; N_w=%d"%(NB,4*NB,NW))
base=rng.standard_normal((NB,8,4)); base/=np.linalg.norm(base,axis=2,keepdims=True)
ALL=np.zeros((4*NB,8,4))
for m in range(NB):
    for e in range(4):
        ALL[m*4+e]=base[m]*np.array([EPS[e][d] for d in DIR])[:,None]
N=4*NB
P("  sanity: M_f should be INVARIANT under the centre maps (plaquette product is unchanged)")
R=plaqs(ALL.reshape(N,8,4))
P("   ReTr per plaquette: base m=0 -> %s"%np.array2string(R[0],precision=10))
P("   invariant? max|R[m,e,s]-R[m,0,s]| = %.2e"%max(np.max(np.abs(R[m*4:m*4+4]-R[m*4][None,:])) for m in range(NB)))
w=rng.standard_normal((NW,4,4)); w/=np.linalg.norm(w,axis=2,keepdims=True)
def tau_idx(e,tau):
    a=int(EPS[e][0]<0); b=int(EPS[e][1]<0)
    return (a^tau[0])+2*(b^tau[1])
for BETA in (1.0,2.0):
    P("")
    P("=== beta = %.2f ==="%BETA)
    S=0.0
    for s in range(4):
        S=S+(1.0-R[:,s]/2.0)
    Mf=np.exp(-BETA/2.0*S)
    K=np.zeros((N,N))
    for i in range(N):
        acc=np.zeros((NW,N))
        for li,(s,d,t) in enumerate(LINKS):
            A=qm(qm(w[:,s,:],ALL[i,li][None,:]),qc(w[:,t,:]))
            acc+=retr(qm(A[:,None,:],qc(ALL[:,li,:])[None,:,:]))
        K[i,:]=np.mean(np.exp(BETA*acc),axis=0)
    Aop=K*(Mf[:,None]*Mf[None,:])/N
    def sector_top(eps):
        Z=np.zeros((N,N))
        for tau in [(0,0),(1,0),(0,1),(1,1)]:
            sgn=(-1.0)**((eps[0]*tau[0]+eps[1]*tau[1]))
            Dm=np.zeros((N,N))
            for m in range(NB):
                for e in range(4):
                    Dm[m*4+e,m*4+tau_idx(e,tau)]=1.0
            Z+=sgn*Dm
        Pe=Z/4.0
        return float(np.linalg.eigvals(Pe@Aop@Pe).real.max())
    l00=sector_top((0,0)); P("   lambda_00 = %.8e"%l00)
    res={}
    for e in [(1,0),(0,1),(1,1)]:
        le=sector_top(e); res[e]=le
        P("   sector %s : lambda = %.8e ; ratio = %.8e ; m = %.8f"%(str(e),le,le/l00,-np.log(le/l00)))
    P("   ==> m_phys = %.8f   [%.0fs]"%(min(-np.log(v/l00) for v in res.values()),time.time()-t0))
P("")
P("  reference L=1 (k=2) : m(1)=0.603407 , m(2)=0.154657")
OUT.close()


