import numpy as np, io, sys, time, itertools
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_f1sq_beta4.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
t0=time.time()
P("dimcheck (CLAUDE.md 7.7): continuous SU(2) ; d_s=3, L=1 -> NL_space=3 ; plaq=C(3,2)*1^3=3 ; tp=3  => TRUE 3+1D")
P("  f_1^2 = sigma_2 (the first state with weight) at beta=1,2,4 ; ratio f_1^2/Var_mu0")
P("EST PEAK: ~1.0 GB")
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
S=np.zeros(NP)
for ci in coms: S+=1.0-ci/2.0
qP=np.mean([ci/2.0 for ci in coms],axis=0)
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
P("%-6s %-16s %-14s %-14s %-14s %-12s"%("beta","m","Var_mu0","sigma_1","sigma_2","s2/Var"))
for beta in (4.0,):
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
    V0=V[:,0]; Z=float(np.sum(V0**2)); mu0=V0**2/Z
    qbar=float(mu0@qP); var=float(mu0@(qP-qbar)**2)
    sig=[]
    for n in range(1,NP):
        cn=float(np.sum(V0*V[:,n]*(qP-qbar)))/Z
        sig.append(cn*cn)
    sig=np.array(sig)
    # find first n with sig>1e-20
    idx=[n for n in range(len(sig)) if sig[n]>1e-20]
    P("%-6.1f %-16.10e %-14.6e %-14.4e %-14.4e %-12.4e"%(beta,m,var,sig[0],sig[1],sig[1]/var))
    P("   completeness: sum sig / Var = %.6f"%(sig.sum()/var))
    P("   first n with sigma>1e-20: %s ; sigma there = %.4e"%((idx[0]+1 if idx else None),(sig[idx[0]] if idx else 0.0)))
    P("   top-5: "+" ".join("%.3e"%x for x in sorted(sig,reverse=True)[:5]))
P("")
P("  CF345 refs: beta=1: Var=7.348e-2, s2=4.586e-2 (s2/Var=0.624); beta=2: Var=4.818e-3, s2=1.442e-11 (s2/Var=3e-9)")
P("  total %.0fs"%(time.time()-t0))
OUT.close()
