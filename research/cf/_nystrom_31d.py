import numpy as np, io, sys, time, itertools
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_nystrom_31d.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
t0=time.time()
P("dimcheck (CLAUDE.md 7.7): continuous SU(2) ; d_s=3, L=1 -> NL_space=3 ; plaq=C(3,2)*L^3=3 ; tp=3  => TRUE 3+1D")
P("EST PEAK: ~1.0 GB")
rng=np.random.default_rng(9091)
def rand_su2(n):
    th=rng.uniform(0,np.pi,int(30*n)+50)
    th=th[np.sin(th)**2>rng.uniform(0,1,len(th))][:n]
    k=len(th); ph=2*np.pi*rng.random(k); ct=2*rng.random(k)-1; st=np.sqrt(1-ct**2)
    return np.stack([np.cos(th),np.sin(th)*st*np.cos(ph),np.sin(th)*st*np.sin(ph),np.sin(th)*ct],axis=1)
NW=400
W=rand_su2(NW); WI=np.concatenate([W[:,0:1],-W[:,1:]],axis=1)
def qm(p,r):
    s=p[...,0]*r[...,0]-np.sum(p[...,1:]*r[...,1:],axis=-1)
    v=p[...,0:1]*r[...,1:]+r[...,0:1]*p[...,1:]+np.cross(p[...,1:],r[...,1:])
    return np.concatenate([s[...,None],v],axis=-1)
def qc(q): return np.concatenate([q[...,0:1],-q[...,1:]],axis=-1)
def retr(q): return 2*q[...,0]
nth=3; nps=2; nph=3
thv=(np.arange(nth)+0.5)*np.pi/nth; eth=np.concatenate([[0],(thv[:-1]+thv[1:])/2,[np.pi]])
psv=(np.arange(nps)+0.5)*np.pi/nps; eps=np.concatenate([[0],(psv[:-1]+psv[1:])/2,[np.pi]])
phv=(np.arange(nph)+0.5)*2*np.pi/nph; dph=2*np.pi/nph
def Ith(a,b): return (2/np.pi)*0.5*((b-a)-(np.sin(2*b)-np.sin(2*a))/2.0)
def Ips(a,b): return 0.5*(np.cos(a)-np.cos(b))
wt=[]; wp=[]
for j in range(nth): wt.append(Ith(eth[j],eth[j+1]))
for j in range(nps): wp.append(Ips(eps[j],eps[j+1]))
wphi=dph/(2*np.pi)
pts=[]; wts=[]
for i0 in range(nth):
    for i1 in range(nth):
        for i2 in range(nth):
            for p1 in range(nps):
                for p2 in range(nps):
                    for k in range(nph):
                        pts.append((thv[i0],thv[i1],thv[i2],psv[p1],psv[p2],phv[k]))
                        wts.append(wt[i0]*wt[i1]*wt[i2]*wp[p1]*wp[p2]*wphi)
pts=np.array(pts); wts=np.array(wts)
P("  #points = %d ; sum w = %.10f (should be 1)"%(len(pts),wts.sum()))
wts=wts/wts.sum()
NP=len(pts)
# representatives
U=np.zeros((3,NP,4))
for idx,(t0_,t1_,t2_,p1,p2,ph) in enumerate(pts):
    U[0,idx]=[np.cos(t0_),0,0,np.sin(t0_)]
    U[1,idx]=[np.cos(t1_),np.sin(t1_)*np.sin(p1),0,np.sin(t1_)*np.cos(p1)]
    U[2,idx]=[np.cos(t2_),np.sin(t2_)*(np.sin(p2)*np.cos(ph)),np.sin(t2_)*(np.sin(p2)*np.sin(ph)),np.sin(t2_)*np.cos(p2)]
Vc=[qc(U[i]) for i in range(3)]
# M_f: three commutators
def rc(a,b,c):
    a0=a/2.0; b0=b/2.0; A=1-a*a/4.0; B=1-b*b/4.0; x=a0*b0-c/2.0
    return 2.0*(c*c/4.0+2*a0*b0*x+a0*a0*B+b0*b0*A-A*B+x*x)
S=np.zeros(NP)
for (i,j) in itertools.combinations(range(3),2):
    a=2*U[i][:,0]; b=2*U[j][:,0]; c=retr(qm(U[i],U[j]))
    S+=1.0-rc(a,b,c)/2.0
P("  S in [%.4f, %.4f] ; #flat (S<1e-3): %d"%(S.min(),S.max(),int((S<1e-3).sum())))
B=np.zeros((3,NP,NW,4))
for i in range(3):
    B[i]=qm(qm(W[None,:,:],U[i][:,None,:]),WI[None,:,:])
P("  precompute %.0fs"%(time.time()-t0))
P("")
P("%-6s %-16s %-16s %-14s %-10s"%("beta","lambda0","mu_eps","ratio","m_phys"))
for beta in (1.0,2.0):
    K=np.zeros((NP,NP))
    for i in range(NP):
        acc=np.zeros((NW,NP))
        for l in range(3):
            D=qm(B[l,i][:,None,:],Vc[l][None,:,:])
            acc+=retr(D)
        K[i,:]=np.mean(np.exp(beta*acc),axis=0)
    Mf=np.exp(-beta/2.0*S)
    A=(Mf[:,None]*K*Mf[None,:])*wts[None,:]
    # centre symmetry: theta->pi-theta, psi->pi-psi, phi->phi
    key=pts.copy(); tgt=pts.copy(); tgt[:,:5]=np.pi-pts[:,:5]
    perm=np.array([int(np.argmin(np.abs(key-tgt[i]).sum(axis=1))) for i in range(NP)])
    Pm=np.zeros((NP,NP)); Pm[np.arange(NP),perm]=1.0
    def top(P):
        Z=P@A@P; return float(np.linalg.eigvals(Z).real.max())
    l0=top(0.5*(np.eye(NP)+Pm)); l1=top(0.5*(np.eye(NP)-Pm))
    P("%-6.2f %-16.8e %-16.8e %-14.8e %-10.6f"%(beta,l0,l1,l1/l0,-np.log(l1/l0)))
    del K
P("")
P("  total %.0fs"%(time.time()-t0))
OUT.close()
