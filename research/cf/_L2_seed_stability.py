import numpy as np, io, sys, time
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_L2_seed_stability.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
t0=time.time()
P("dimcheck (CLAUDE.md 7.7): continuous SU(2) ; d_s=2, L=2 -> NL_space=8 ; plaq=C(2,2)*4=4 ; tp=8 => 2+1D (NOT 4D)")
P("EST PEAK: ~1.0 GB")
P("  SEED STABILITY TEST at beta=2 : is the near-degeneracy (ratios ~0.98) real or sampling noise?")
def qm(p,r):
    s=p[...,0]*r[...,0]-np.sum(p[...,1:]*r[...,1:],axis=-1)
    v=p[...,0:1]*r[...,1:]+r[...,0:1]*p[...,1:]+np.cross(p[...,1:],r[...,1:])
    return np.concatenate([s[...,None],v],axis=-1)
def qc(q): return np.concatenate([q[...,0:1],-q[...,1:]],axis=-1)
def retr(q): return 2*q[...,0]
def tgt(s,d):
    i,j=s%2,s//2
    return ((i+1)%2)+2*j if d==0 else i+2*((j+1)%2)
LINKS=[(s,d,tgt(s,d)) for d in range(2) for s in range(4)]
IDX={(s,d):i for i,(s,d,t) in enumerate(LINKS)}
DIR=np.array([d for (s,d,t) in LINKS])
EPS=[(1.0,1.0),(-1.0,1.0),(1.0,-1.0),(-1.0,-1.0)]
def plaqs(U):
    out=[]
    for s in range(4):
        sup=tgt(s,1); sr=tgt(s,0)
        Pm=qm(qm(qm(U[...,IDX[(s,0)],:],U[...,IDX[(sr,1)],:]),
                 qc(U[...,IDX[(sup,0)],:])),qc(U[...,IDX[(s,1)],:]))
        out.append(retr(Pm))
    return np.stack(out,axis=-1)
def tau_idx(e,tau):
    a=int(EPS[e][0]<0); b=int(EPS[e][1]<0)
    return (a^tau[0])+2*(b^tau[1])
NB=150; NW=100; BETA=2.0
for SEED in (11,22,33):
    rng=np.random.default_rng(SEED)
    base=rng.standard_normal((NB,8,4)); base/=np.linalg.norm(base,axis=2,keepdims=True)
    ALL=np.zeros((4*NB,8,4))
    for m in range(NB):
        for e in range(4):
            ALL[m*4+e]=base[m]*np.array([EPS[e][d] for d in DIR])[:,None]
    N=4*NB
    R=plaqs(ALL)
    w=rng.standard_normal((NW,4,4)); w/=np.linalg.norm(w,axis=2,keepdims=True)
    S=sum(1.0-R[:,s]/2.0 for s in range(4)); Mf=np.exp(-BETA/2.0*S)
    K=np.zeros((N,N))
    for i in range(N):
        acc=np.zeros((NW,N))
        for li,(s,d,t) in enumerate(LINKS):
            A=qm(qm(w[:,s,:],ALL[i,li][None,:]),qc(w[:,t,:]))
            acc+=retr(qm(A[:,None,:],qc(ALL[:,li,:])[None,:,:]))
        K[i,:]=np.mean(np.exp(BETA*acc),axis=0)
    Aop=K*(Mf[:,None]*Mf[None,:])/N
    def stop(eps):
        Z=np.zeros((N,N))
        for tau in [(0,0),(1,0),(0,1),(1,1)]:
            sgn=(-1.0)**((eps[0]*tau[0]+eps[1]*tau[1]))
            Dm=np.zeros((N,N))
            for m in range(NB):
                for e in range(4): Dm[m*4+e,m*4+tau_idx(e,tau)]=1.0
            Z+=sgn*Dm
        Pe=Z/4.0
        return float(np.linalg.eigvals(Pe@Aop@Pe).real.max())
    l00=stop((0,0)); r={e:stop(e)/l00 for e in [(1,0),(0,1),(1,1)]}
    P("  seed %2d : lambda_00=%.6e ; ratios = %.5f %.5f %.5f ; m_min=%.6f  [%.0fs]"%(
        SEED,l00,r[(1,0)],r[(0,1)],r[(1,1)],min(-np.log(v) for v in r.values()),time.time()-t0))
P("")
P("  => if the ratios vary strongly between seeds they are sampling noise (600 points in 12 dims).")
OUT.close()
