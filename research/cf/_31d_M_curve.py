import numpy as np, io, sys, time, itertools
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_31d_M_curve.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
t0=time.time()
P("dimcheck (CLAUDE.md 7.7): continuous SU(2) ; d_s=3, L=1 -> NL_space=3 ; plaq=C(3,2)*1^3=3 ; tp=3  => TRUE 3+1D")
P("  DECISIVE: the 3+1D curve of M(beta) = m exp((2 pi^2/11) beta)")
P("  known: beta=1 -> m=0.3315 -> M=1.994 ; beta=2 -> m=0.0303 -> M=1.097  (DECREASING)")
P("EST PEAK: ~0.6 GB")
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
S=np.zeros(NP)
for (i,j) in itertools.combinations(range(3),2):
    a=2*U[i][:,0]; b=2*U[j][:,0]; c=retr(qm(U[i],U[j]))
    S+=1.0-rc(a,b,c)/2.0
NW=300
RATE=2*np.pi**2/11
P("")
P("%-8s %-14s %-14s %-14s %-12s %-12s"%("beta","lambda0","lambda1","ratio","m_true","M"))
res={}
for SEED in (101,202):
    rng=np.random.default_rng(SEED)
    W=rand_su2(rng,NW); WI=qc(W)
    B=[np.array([qm(qm(W,U[i][k]),WI) for k in range(NP)]) for i in range(3)]
    for beta in (0.25,0.50):
        K=np.zeros((NP,NP))
        for k in range(NP):
            acc=np.zeros((NW,NP))
            for l in range(3):
                acc+=retr(qm(B[l][k][:,None,:],Vc[l][None,:,:]))
            K[k,:]=np.mean(np.exp(beta*acc),axis=0)
        Mf=np.exp(-beta/2.0*S)
        A=(Mf[:,None]*K*Mf[None,:])*wts[None,:]
        ev=np.sort(np.linalg.eigvals(A).real)[::-1]
        l0,l1=float(ev[0]),float(ev[1])
        m=-np.log(l1/l0)
        P("%-8.2f %-14.8e %-14.8e %-14.8e %-12.6f %-12.6f"%(beta,l0,l1,l1/l0,m,m*np.exp(RATE*beta)))
        res.setdefault(beta,[]).append(m)
P("")
P("  summary of the 3+1D M curve:")
P("     beta=0.25 : M = %.4f"%np.mean(res[0.25]) if 0.25 in res else "")
if 0.25 in res: P("     beta=0.25 : M = %.4f"%(np.mean(res[0.25])*np.exp(RATE*0.25)))
if 0.50 in res: P("     beta=0.50 : M = %.4f"%(np.mean(res[0.50])*np.exp(RATE*0.50)))
P("     beta=1.00 : M = 1.994   (CF236)")
P("     beta=2.00 : M = 1.097   (CF236)")
P("")
P("  total %.0fs"%(time.time()-t0))
OUT.close()
