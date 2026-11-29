import numpy as np, io, sys, time, itertools
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_31d_gaussleg.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
t0=time.time()
P("dimcheck (CLAUDE.md 7.7): continuous SU(2) ; d_s=3, L=1 -> NL_space=3 ; plaq=C(3,2)*1^3=3 ; tp=3  => TRUE 3+1D")
P("  GAUSS-LEGENDRE quadrature on SU(2) (instead of midpoint) => exponential convergence ?")
P("  Haar: dw = (1/(2 pi^2)) sin^2(alpha) dalpha dOmega  =>  GL in cos(alpha) with weight sqrt(1-c^2)")
P("  compare beta=3: midpoint 288->0.00184840, 768->0.0020194119, 6144->0.0023235487")
P("EST PEAK: ~0.9 GB")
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
def gl_nodes(n):
    x,w=np.polynomial.legendre.leggauss(n); return x,w
def quad_gl(nc,nt,nph):
    # cos(alpha) in [-1,1] with weight sqrt(1-c^2)
    c,wc=gl_nodes(nc)
    wc=wc*np.sqrt(np.maximum(1-c*c,0.0))
    # cos(theta) in [-1,1], weight 1
    ct,wt=gl_nodes(nt)
    # phi uniform on [0,2pi)
    ph=(np.arange(nph)+0.5)*2*np.pi/nph
    A,T,PH=np.meshgrid(np.arccos(c),np.arccos(ct),ph,indexing='ij')
    Ww=np.einsum('i,j,k->ijk',wc,wt,np.full(nph,2*np.pi/nph)).reshape(-1)
    sa=np.sin(A); st=np.sin(T)
    W=np.stack([np.cos(A),sa*st*np.cos(PH),sa*st*np.sin(PH),sa*np.cos(T)],axis=-1).reshape(-1,4)
    Ww=Ww*Ww.sum()  # placeholder
    return W,Ww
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
sw=np.sqrt(wts)
beta=3.0
P("")
P("%-14s %-8s %-18s %-16s"%("GL (nc,nt,nph)","npts","lambda0","m"))
for (nc,nt,nph) in ((6,6,8),(8,8,12),(10,10,14),(12,12,18)):
    c,wc=gl_nodes(nc); wc=wc*np.sqrt(np.maximum(1-c*c,0.0))
    ct,wt2=gl_nodes(nt)
    ph=(np.arange(nph)+0.5)*2*np.pi/nph
    A,T,PH=np.meshgrid(np.arccos(c),np.arccos(ct),ph,indexing='ij')
    Ww=(wc[:,None,None]*wt2[None,:,None]*np.full((nc,nt,nph),2*np.pi/nph)).reshape(-1)
    sa=np.sin(A); st=np.sin(T)
    Wq=np.stack([np.cos(A),sa*st*np.cos(PH),sa*st*np.sin(PH),sa*np.cos(T)],axis=-1).reshape(-1,4)
    # normalize Haar: dw = (1/(2 pi^2)) sin^2 alpha dalpha dOmega
    # int_0^pi sin^2 alpha dalpha = pi/2 ; int dOmega = 4 pi => total = (1/(2pi^2))*(pi/2)*(4pi) = 1
    Ww=Ww/(2*np.pi**2)
    Wq_=Ww.copy()
    WI=qc(Wq); NWq=Wq.shape[0]
    K=np.zeros((NP,NP))
    for k in range(NP):
        acc=np.zeros((NWq,NP))
        for l in range(3):
            acc+=retr(qm(qm(qm(Wq,U[l][k]),WI)[:,None,:],Vc[l][None,:,:]))
        K[k,:]=Wq_@np.exp(beta*acc)
    K=0.5*(K+K.T)
    Mf=np.exp(-beta/2.0*S)
    At=sw[:,None]*Mf[:,None]*K*Mf[None,:]*sw[None,:]; At=0.5*(At+At.T)
    nrm=np.abs(At).max()
    ev=np.linalg.eigvalsh(At/nrm)[::-1]*nrm
    r=ev[1]/ev[0]
    m=-np.log(r)
    P("%-14s %-8d %-18.8e %-16.10f"%("(%d,%d,%d)"%(nc,nt,nph),NWq,ev[0],m))
    P("   [%.0fs]"%(time.time()-t0))
P("")
P("  midpoint refs: 288->0.00184840, 768->0.0020194119, 6144->0.0023235487")
P("  total %.0fs"%(time.time()-t0))
OUT.close()
