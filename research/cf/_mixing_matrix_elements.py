import numpy as np, io, sys, time, itertools
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_mixing_matrix_elements.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
t0=time.time()
P("dimcheck (CLAUDE.md 7.7): continuous SU(2) ; d_s=3, L=1 -> NL=3, plaq=3, tp=3 => TRUE 3+1D")
P("  MECHANISM TEST: the mixing matrix elements <v1|M_f^2|v0> and <v1|K|v0> ; their beta-rates")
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
P("%-6s %-16s %-16s %-16s %-16s"%("beta","|Mmm|","|Kmm|","ln|Mmm|","ln|Kmm|"))
prevM=None; prevK=None
for beta in (1.0,2.0,4.0,8.0):
    K=np.zeros((NP,NP))
    for k in range(NP):
        acc=np.zeros((NW,NP))
        for l in range(3):
            acc+=retr(qm(B[l][k][:,None,:],Vc[l][None,:,:]))
        K[k,:]=np.mean(np.exp(beta*acc),axis=0)
    Mf2=np.exp(-beta*S)
    A=(Mf2[:,None]*K*np.ones((1,NP)))*0
    Mf=np.exp(-beta/2.0*S)
    A=(Mf[:,None]*K*Mf[None,:])*wts[None,:]
    ev,V=np.linalg.eig(A); o=np.argsort(ev.real)[::-1]; ev=ev.real[o]; V=V[:,o].real
    v0=V[:,0]; v1=V[:,1]
    # weights: v are eigenvectors of A = M K diag(w); the symmetric form uses v*sqrt(w)
    p0=v0*np.sqrt(wts); p0=p0/np.linalg.norm(p0)
    p1=v1*np.sqrt(wts); p1=p1/np.linalg.norm(p1)
    Mm=float(abs(np.sum(p1*Mf2*p0)))       # <v1|M_f^2|v0> (with the L^2 weights absorbed)
    p0v=p0/np.sqrt(wts); Km=float(abs(np.sum(p1*np.sqrt(wts)*(K@p0v))))
    lM=np.log(max(Mm,1e-300)); lK=np.log(max(Km,1e-300))
    P("%-6.2f %-16.6e %-16.6e %-16.6f %-16.6f"%(beta,Mm,Km,lM,lK))
    if prevM is not None:
        P("        rates: M_f^2 -> %.4f ; K -> %.4f"%((lM-prevM[0])/(beta-prevM[1]),(lK-prevK[0])/(beta-prevK[1])))
    prevM=(lM,beta); prevK=(lK,beta)
P("")
P("  total %.0fs"%(time.time()-t0))
OUT.close()

