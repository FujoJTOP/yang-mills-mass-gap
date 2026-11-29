import numpy as np, io, sys, time, itertools
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_f1sq_31d.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
t0=time.time()
P("dimcheck (CLAUDE.md 7.7): continuous SU(2) ; d_s=3, L=1 -> NL_space=3 ; plaq=C(3,2)*1^3=3 ; tp=3  => TRUE 3+1D")
P("  RESIDUE f_1^2 = sigma_1 = |<0|q_0|1>|^2 at d_s=3 with GL quadrature")
P("  (CF309 measure: sigma_n = c_n^2 , c_n = sum_i w_i V_{0i}V_{ni}(q_i-qbar))")
P("EST PEAK: ~1.0 GB")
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
coms=[]
for (i,j) in itertools.combinations(range(3),2):
    coms.append(retr(qm(U[i],U[j])))
S=np.zeros(NP)
for ci in coms:
    S+=1.0-ci/2.0
qP=np.mean([ci/2.0 for ci in coms],axis=0)
sw=np.sqrt(wts)
nc,nt,nph=10,10,14
c,wc=gl_nodes(nc); wc=wc*np.sqrt(np.maximum(1-c*c,0.0))
ct,wt2=gl_nodes(nt)
phn=(np.arange(nph)+0.5)*2*np.pi/nph
A,T,PH=np.meshgrid(np.arccos(c),np.arccos(ct),phn,indexing='ij')
Ww=(wc[:,None,None]*wt2[None,:,None]*np.full((nc,nt,nph),2*np.pi/nph)).reshape(-1)/(2*np.pi**2)
sa=np.sin(A); st=np.sin(T)
Wq=np.stack([np.cos(A),sa*st*np.cos(PH),sa*st*np.sin(PH),sa*np.cos(T)],axis=-1).reshape(-1,4)
WI=qc(Wq); NWq=Wq.shape[0]
P("")
P("%-6s %-14s %-14s %-14s %-12s"%("beta","sigma_1","Var_mu0","ratio","completeness"))
for beta in (2.0,3.0):
    K=np.zeros((NP,NP))
    for k in range(NP):
        acc=np.zeros((NWq,NP))
        for l in range(3):
            acc+=retr(qm(qm(qm(Wq,U[l][k]),WI)[:,None,:],Vc_l[None,:,:]) ) if False else 0
        # (recompute correctly below)
    # correct build
    Vc=[qc(U[i]) for i in range(3)]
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
    V0=V[:,0]; mu0=wts*V0**2; mu0=mu0/mu0.sum()
    qbar=float(mu0@qP); var=float(mu0@(qP-qbar)**2)
    sig=[]
    for n in range(1,NP):
        cn=float(np.sum(wts*V0*V[:,n]*(qP-qbar)))
        sig.append(cn*cn)
    sig=np.array(sig)
    P("%-6.1f %-14.6e %-14.6e %-14.6e %-12.4f"%(beta,sig[0],var,sig[0]/var,sig.sum()/var))
    P("   m=%.6f ; sum all n = %.6e ; Var=%.6e"%(m,sig.sum(),var))
    P("   [%.0fs]"%(time.time()-t0))
P("")
P("  CF306 used d_s=2 and got sigma_1/Var ~ 1e-32 (gauge mode). d_s=3 should differ (CF295).")
P("  total %.0fs"%(time.time()-t0))
OUT.close()
