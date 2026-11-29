import numpy as np, io, sys, time, itertools
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_disc_error_31d.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
t0=time.time()
P("dimcheck (CLAUDE.md 7.7): continuous SU(2) ; d_s=3, L=1 -> NL_space=3 ; plaq=C(3,2)*1^3=3 ; tp=3  => TRUE 3+1D")
P("  DISCRETIZATION ERROR of m(2) in 3+1D: compare outer grids 324 (3,2,3) vs 729 (3,3,3)")
P("  same deterministic quadrature (6,6,8)=288 points, same beta=2")
P("EST PEAK: ~1.2 GB")
def qm(p,r):
    s=p[...,0]*r[...,0]-np.sum(p[...,1:]*r[...,1:],axis=-1)
    v=p[...,0:1]*r[...,1:]+r[...,0:1]*p[...,1:]+np.cross(p[...,1:],r[...,1:])
    return np.concatenate([s[...,None],v],axis=-1)
def qc(q): return np.concatenate([q[...,0:1],-q[...,1:]],axis=-1)
def retr(q): return 2*q[...,0]
def Ith(a,b): return (2/np.pi)*0.5*((b-a)-(np.sin(2*b)-np.sin(2*a))/2.0)
def Ips(a,b): return 0.5*(np.cos(a)-np.cos(b))
def rc(a,b,c):
    a0=a/2.0; b0=b/2.0; A=1-a*a/4.0; B=1-b*b/4.0; x=a0*b0-c/2.0
    return 2.0*(c*c/4.0+2*a0*b0*x+a0*a0*B+b0*b0*A-A*B+x*x)
def quad_su2(na,nt,np_):
    ca=(np.arange(na)+0.5)*2.0/na-1.0
    al=np.arccos(ca); th=(np.arange(nt)+0.5)*np.pi/nt; ph=(np.arange(np_)+0.5)*2*np.pi/np_
    A,T,PH=np.meshgrid(al,th,ph,indexing='ij')
    sa=np.sin(A); st=np.sin(T)
    W=np.stack([np.cos(A),sa*st*np.cos(PH),sa*st*np.sin(PH),sa*np.cos(T)],axis=-1).reshape(-1,4)
    return W,np.full(W.shape[0],1.0/W.shape[0])
W,wgt=quad_su2(6,6,8); WI=qc(W); NWq=W.shape[0]
P("")
P("%-16s %-8s %-18s %-14s"%("grid","N","lambda1/lambda0 - 1","m"))
for (nth,nps,nph) in ((3,3,3),(4,3,4)):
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
    sw=np.sqrt(wts)
    beta=2.0
    K=np.zeros((NP,NP))
    for k in range(NP):
        acc=np.zeros((NWq,NP))
        for l in range(3):
            acc+=retr(qm(qm(W,U[l][k])[:,None,:] if False else qm(qm(W,U[l][k]),WI)[:,None,:],Vc[l][None,:,:]))
        K[k,:]=wgt@np.exp(beta*acc)
    K=0.5*(K+K.T)
    Mf=np.exp(-beta/2.0*S)
    At=sw[:,None]*Mf[:,None]*K*Mf[None,:]*sw[None,:]; At=0.5*(At+At.T)
    nrm=np.abs(At).max()
    ev=np.linalg.eigvalsh(At/nrm)[::-1]*nrm
    r=ev[1]/ev[0]
    P("%-16s %-8d %-18.6e %-14.10f"%("(%d,%d,%d)"%(nth,nps,nph),NP,r-1.0,-np.log(r)))
    P("     [%.0fs]"%(time.time()-t0))
P("")
P("  CF315 (324-pt grid, 288 quad): m(2) = 0.0267371165")
P("  total %.0fs"%(time.time()-t0))
OUT.close()
