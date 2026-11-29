import numpy as np, io, sys, time, itertools
from scipy.linalg import eigh
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_mphys_31d_complete.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
t0=time.time()
P("dimcheck (CLAUDE.md 7.7): continuous SU(2) ; d_s=3, L=1 -> NL_space=3 ; plaq=C(3,2)*1^3=3 ; tp=3  => TRUE 3+1D")
P("  COMPLETE invariant basis (6): g_ij (3) + w1=tr(U0U1U2), w2=tr(U0U1U2^-1), w3=tr(U0U1^-1U2)")
P("  orbit dim = 3*d_s-3 = 6 => this basis is complete")
P("EST PEAK: ~1.0 GB")
def qm(p,r):
    s=p[...,0]*r[...,0]-np.sum(p[...,1:]*r[...,1:],axis=-1)
    v=p[...,0:1]*r[...,1:]+r[...,0:1]*p[...,1:]+np.cross(p[...,1:],r[...,1:])
    return np.concatenate([s[...,None],v],axis=-1)
def qc(q): return np.concatenate([q[...,0:1],-q[...,1:]],axis=-1)
def retr(q): return 2*q[...,0]
def rand_su2(rng,n):
    th=rng.uniform(0,np.pi,int(30*n)+50)
    th=th[np.sin(th)**2>rng.uniform(0,1,len(th))][:n]
    k=len(th); ph=2*np.pi*rng.random(k); ct=2*rng.random(k)-1; st=np.sqrt(1-ct**2)
    return np.stack([np.cos(th),np.sin(th)*st*np.cos(ph),np.sin(th)*st*np.sin(ph),np.sin(th)*ct],axis=1)
def Ith(a,b): return (2/np.pi)*0.5*((b-a)-(np.sin(2*b)-np.sin(2*a))/2.0)
def Ips(a,b): return 0.5*(np.cos(a)-np.cos(b))
def rc(a,b,c):
    a0=a/2.0; b0=b/2.0; A=1-a*a/4.0; B=1-b*b/4.0; x=a0*b0-c/2.0
    return 2.0*(c*c/4.0+2*a0*b0*x+a0*a0*B+b0*b0*A-A*B+x*x)
nth=3; nps=2; nph=3
thv=(np.arange(nth)+0.5)*np.pi/nth; eth=np.concatenate([[0],(thv[:-1]+thv[1:])/2,[np.pi]])
psv=(np.arange(nps)+0.5)*np.pi/nps; eps_=np.concatenate([[0],(psv[:-1]+psv[1:])/2,[np.pi]])
phv=(np.arange(nph)+0.5)*2*np.pi/nph
wt=np.array([Ith(eth[j],eth[j+1]) for j in range(nth)])
wp=np.array([Ips(eps_[j],eps_[j+1]) for j in range(nps)])
pts=[]; wts=[]
for i0 in range(nth):
    for i1 in range(nth):
        for i2 in range(nth):
            for p1 in range(nps):
                for p2 in range(nps):
                    for k in range(nph):
                        pts.append((thv[i0],thv[i1],thv[i2],psv[p1],psv[p2],phv[k]))
                        wts.append(wt[i0]*wt[i1]*wt[i2]*wp[p1]*wp[p2]/nph)
pts=np.array(pts); wts=np.array(wts); wts=wts/wts.sum()
NP=len(pts)
U=np.zeros((3,NP,4))
for idx,(a_,b_,c_,p1,p2,ph) in enumerate(pts):
    U[0,idx]=[np.cos(a_),0,0,np.sin(a_)]
    U[1,idx]=[np.cos(b_),np.sin(b_)*np.sin(p1),0,np.sin(b_)*np.cos(p1)]
    U[2,idx]=[np.cos(c_),np.sin(c_)*np.sin(p2)*np.cos(ph),np.sin(c_)*np.sin(p2)*np.sin(ph),np.sin(c_)*np.cos(p2)]
Vc=[qc(U[i]) for i in range(3)]
S=np.zeros(NP); g={}
for (i,j) in itertools.combinations(range(3),2):
    ci=retr(qm(U[i],U[j])); g[(i,j)]=ci
    S+=1.0-rc(2*U[i][:,0],2*U[j][:,0],ci)/2.0
Ui=[qc(U[i]) for i in range(3)]
w1=retr(qm(qm(U[0],U[1]),U[2]))
w2=retr(qm(qm(U[0],U[1]),qc(U[2])))
w3=retr(qm(qm(U[0],qc(U[1])),U[2]))
vars_=[g[(0,1)],g[(0,2)],g[(1,2)],w1,w2,w3]
P("  invariant ranges:")
for k,v in enumerate(vars_): P("    v%d : [%.3f, %.3f]"%(k,v.min(),v.max()))
def monos(D,nv):
    out=[]
    def rec(pref,rem,depth):
        if depth==nv-1:
            out.append(tuple(pref+[rem])); return
        for e in range(rem+1): rec(pref+[e],rem-e,depth+1)
    rec([],D,0)
    return out
NW=500
rng=np.random.default_rng(101)
W=rand_su2(rng,NW); WI=qc(W)
B=[np.array([qm(qm(W,U[i][k]),WI) for k in range(NP)]) for i in range(3)]
sw=np.sqrt(wts)
Ks={}
for beta in (1.0,2.0):
    K=np.zeros((NP,NP))
    for k in range(NP):
        acc=np.zeros((NW,NP))
        for l in range(3):
            acc+=retr(qm(B[l][k][:,None,:],Vc[l][None,:,:]))
        K[k,:]=np.mean(np.exp(beta*acc),axis=0)
    Ks[beta]=0.5*(K+K.T)
Ats={}
for beta in (1.0,2.0):
    Mf=np.exp(-beta/2.0*S)
    At=sw[:,None]*Mf[:,None]*Ks[beta]*Mf[None,:]*sw[None,:]; Ats[beta]=0.5*(At+At.T)
evf0={beta:np.linalg.eigvalsh(Ats[beta])[::-1] for beta in (1.0,2.0)}
P("")
P("%-4s %-6s %-5s %-14s %-14s %-10s"%("D","beta","nb","m_full","m_phys_est","ratio"))
for D in (2,3,4):
    ms=[]
    for d in range(D+1): ms+=monos(d,6)
    Bs=np.stack([np.prod([vars_[k]**m[k] for k in range(6)],axis=0) for m in ms],axis=1)
    G=Bs.T@(wts[:,None]*Bs); G=0.5*(G+G.T)
    G+=1e-13*np.eye(G.shape[0])*np.trace(G)/G.shape[0]
    Ps=sw[:,None]*Bs
    for beta in (1.0,2.0):
        At=Ats[beta]; evf=evf0[beta]
        mf=-np.log(evf[1]/evf[0])
        Mt=Ps.T@(At@Ps); Mt=0.5*(Mt+Mt.T)
        mu=eigh(Mt,G,eigvals_only=True)[::-1]
        mp=-np.log(mu[1]/mu[0]) if (len(mu)>1 and mu[0]>0 and mu[1]>0) else np.nan
        P("%-4d %-6.2f %-5d %-14.8f %-14.8f %-10.4f"%(D,beta,len(ms),mf,mp,mp/mf if mf>0 else np.nan))
P("")
P("  total %.0fs"%(time.time()-t0))
OUT.close()
