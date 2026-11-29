import numpy as np, io, sys, time, itertools
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_vG_signs.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
t0=time.time()
P("dimcheck (CLAUDE.md 7.7): continuous SU(2) ; d_s=3, L=1 -> NL_space=3 ; plaq=C(3,2)*1^3=3 ; tp=3  => TRUE 3+1D")
P("  PF eigenbasis: M_n = sum_i V_ni O_i V_0i , V_0>0, O_i = (1/4)tr F^2 >= 0")
P("  question: sign structure of V_1 (must change sign) and the signed sum M_1")
P("EST PEAK: ~0.9 GB")
def qm(p,r):
    s=p[...,0]*r[...,0]-np.sum(p[...,1:]*r[...,1:],axis=-1)
    v=p[...,0:1]*r[...,1:]+r[...,0:1]*p[...,1:]+np.cross(p[...,1:],r[...,1:])
    return np.concatenate([s[...,None],v],axis=-1)
def qc(q): return np.concatenate([q[...,0:1],-q[...,1:]],axis=-1)
def retr(q): return 2*q[...,0]
def Ith(a,b): return (2/np.pi)*0.5*((b-a)-(np.sin(2*b)-np.sin(2*a))/2.0)
def Ips(a,b): return 0.5*(np.cos(a)-np.cos(b))
def gl_nodes(n):
    return np.polynomial.legendre.leggauss(n)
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
coms=[retr(qm(U[i],U[j])) for (i,j) in itertools.combinations(range(3),2)]
# O_i = (1/4) tr F^2  <->  mean deficit
Oi=np.mean([1.0-ci/2.0 for ci in coms],axis=0)
S=np.zeros(NP)
for ci in coms: S+=1.0-ci/2.0
sw=np.sqrt(wts)
nc,nt,nph=8,8,12
c,wc=gl_nodes(nc); wc=wc*np.sqrt(np.maximum(1-c*c,0.0))
ct,wt2=gl_nodes(nt)
phn=(np.arange(nph)+0.5)*2*np.pi/nph
A,T,PH=np.meshgrid(np.arccos(c),np.arccos(ct),phn,indexing='ij')
Ww=(wc[:,None,None]*wt2[None,:,None]*np.full((nc,nt,nph),2*np.pi/nph)).reshape(-1)/(2*np.pi**2)
sa=np.sin(A); st=np.sin(T)
Wq=np.stack([np.cos(A),sa*st*np.cos(PH),sa*st*np.sin(PH),sa*np.cos(T)],axis=-1).reshape(-1,4)
WI=qc(Wq); NWq=Wq.shape[0]
P("")
P("%-6s %-16s %-12s %-12s %-14s %-14s"%("beta","m","V0>0?","V1 signs","M_1","M_1^2/Var"))
for beta in (1.0,2.0):
    K=np.zeros((NP,NP))
    for k in range(NP):
        acc=np.zeros((NWq,NP))
        for l in range(3):
            acc+=retr(qm(qm(qm(Wq,U[l][k]),WI)[:,None,:],Vc[l][None,:,:]))
        K[k,:]=Ww@np.exp(beta*acc)
    K=0.5*(K+K.T)
    Mf=np.exp(-beta/2.0*S)
    At=sw[:,None]*Mf[:,None]*K*Mf[None,:]*sw[None,:]; At=0.5*(At+At.T)
    nrm=np.abs(At).max()
    ev,V=np.linalg.eigh(At/nrm); o=np.argsort(ev)[::-1]; ev=ev[o]*nrm; V=V[:,o]
    m=-np.log(ev[1]/ev[0])
    V0=V[:,0]; V1=V[:,1]
    npos=int(np.sum(V0>0)); nneg=int(np.sum(V0<0))
    s1=("+" if V1[0]>0 else "-")
    npos1=int(np.sum(V1>0)); nneg1=int(np.sum(V1<0))
    M1=float(np.sum(V1*Oi*V0))
    var=float(np.sum(wts*V0**2*(Oi-float(np.sum(wts*V0**2*Oi)/np.sum(wts*V0**2)))**2))
    P("%-6.1f %-16.10e %-12s %-12s %-14.6e %-14.6e"%(beta,m,"%d+/%d-"%(npos,nneg),"%d+/%d-"%(npos1,nneg1),M1,M1*M1/max(var,1e-300)))
P("")
P("  V0 should be all-positive (PF) ; V1 must change sign (orthogonality)")
P("  M_1 = sum V1_i O_i V0_i is a SIGNED sum (O_i>=0, V0>0, V1 sign-changing)")
P("  total %.0fs"%(time.time()-t0))
OUT.close()
