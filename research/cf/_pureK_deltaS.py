import numpy as np, io, sys, time, itertools
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_pureK_deltaS.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
t0=time.time()
P("dimcheck (CLAUDE.md 7.7): continuous SU(2) ; d_s=3, L=1 -> NL=3, plaq=3, tp=3 => 3+1D ; and d_s=2, L=1")
P("  TEST: for T = K (NO M_f), the eigenvectors are Peter-Weyl => Delta<S> should be beta-INDEPENDENT")
P("  compare with T = M_f^2 K (which decays like e^{-2.4 beta} in 3+1D, CF252)")
P("EST PEAK: ~0.8 GB")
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
# ---------- d_s=3, L=1 ----------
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
NW=200
rng=np.random.default_rng(101)
W=rand_su2(rng,NW); WI=qc(W)
B=[np.array([qm(qm(W,U[i][k]),WI) for k in range(NP)]) for i in range(3)]
P("")
P("=== 3+1D, L=1 (%d points) ==="%NP)
P("%-8s %-14s %-14s %-14s %-14s"%("beta","<S>_0","<S>_1","Delta<S>","ln Delta"))
for beta in (1.0,2.0,4.0,8.0):
    K=np.zeros((NP,NP))
    for k in range(NP):
        acc=np.zeros((NW,NP))
        for l in range(3):
            acc+=retr(qm(B[l][k][:,None,:],Vc[l][None,:,:]))
        K[k,:]=np.mean(np.exp(beta*acc),axis=0)
    # (a) pure K
    A1=K*wts[None,:]
    ev1,V1=np.linalg.eig(A1); o=np.argsort(ev1.real)[::-1]; V1=V1[:,o].real
    g1=np.abs(V1[:,0])**2*wts; g1=g1/g1.sum(); s10=float(g1@S)
    g1b=np.abs(V1[:,1])**2*wts; g1b=g1b/g1b.sum(); s11=float(g1b@S)
    # (b) full T
    Mf=np.exp(-beta/2.0*S)
    A2=(Mf[:,None]*K*Mf[None,:])*wts[None,:]
    ev2,V2=np.linalg.eig(A2); o2=np.argsort(ev2.real)[::-1]; V2=V2[:,o2].real
    g2=np.abs(V2[:,0])**2*wts; g2=g2/g2.sum(); s20=float(g2@S)
    g2b=np.abs(V2[:,1])**2*wts; g2b=g2b/g2b.sum(); s21=float(g2b@S)
    d1=s10-s11; d2=s20-s21
    P("%-8.2f %-14.8f %-14.8f %-14.6e %-14.6f   |  pure-K: Delta=%.6e"%(beta,s20,s21,d2,np.log(d2) if d2>1e-300 else -700,d1))
P("")
P("  => pure-K Delta<S> should be beta-independent (Peter-Weyl). Compare with the full Delta<S>.")
P("  total %.0fs"%(time.time()-t0))
OUT.close()
