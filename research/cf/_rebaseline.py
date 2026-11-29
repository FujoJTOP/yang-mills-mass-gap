import numpy as np, io, sys, time, itertools
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_rebaseline.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
t0=time.time()
P("dimcheck (CLAUDE.md 7.7): RE-BASELINE with the CORRECT S = sum_P (1 - c_P/2), c_P = Re tr(U_i U_j) DIRECT")
P("  (CF341: rc(a,b,c) was wrong by ~2, so all previous numbers are invalid)")
P("  2+1D (d_s=2, L=1): NL=2, plaq=1, tp=2 ; 3+1D (d_s=3, L=1): NL=3, plaq=3, tp=3")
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
# ---------- 2+1D: 108-pt (a,b,c) grid ----------
n=6; nc=3
edges=np.linspace(-2,2,n+1); av=(edges[:-1]+edges[1:])/2; da=4.0/n
pts=[]; wts=[]
for ia in range(n):
    for ib in range(n):
        a=av[ia]; b=av[ib]
        rad=np.sqrt(max((4-a*a)*(4-b*b),0))/2.0
        for ic in range(nc):
            c=a*b/2.0+rad*(2*(ic+0.5)/nc-1)
            pts.append((a,b,c)); wts.append(da*da*2*rad/nc)
pts=np.array(pts); wts=np.array(wts)*(1/(4*np.pi**2)); wts=wts/wts.sum()
NP21=len(pts)
def rep(a,b,c):
    th0=np.arccos(np.clip(a/2,-1,1)); th1=np.arccos(np.clip(b/2,-1,1))
    s0=np.sin(th0); s1=np.sin(th1); den=s0*s1
    psi=0.0 if den<1e-9 else np.arccos(np.clip((np.cos(th0)*np.cos(th1)-c/2.0)/den,-1,1))
    return (np.array([np.cos(th0),0,0,s0]), np.array([np.cos(th1),s1*np.sin(psi),0,s1*np.cos(psi)]))
U0=np.array([rep(*p)[0] for p in pts]); U1=np.array([rep(*p)[1] for p in pts])
Vc21=[qc(U0),qc(U1)]
com21=retr(qm(U0,U1))
S21=1.0-com21/2.0     # CORRECT
sw21=np.sqrt(wts)
W,wgt=gl_nodes(8); c8,wc8=W, wgt*np.sqrt(np.maximum(1-W*W,0.0))
ct8,wt8=gl_nodes(8)
ph8=(np.arange(12)+0.5)*2*np.pi/12
A,T,PH=np.meshgrid(np.arccos(c8),np.arccos(ct8),ph8,indexing='ij')
Ww21=(wc8[:,None,None]*wt8[None,:,None]*np.full((8,8,12),2*np.pi/12)).reshape(-1)/(2*np.pi**2)
sa=np.sin(A); st=np.sin(T)
Wq21=np.stack([np.cos(A),sa*st*np.cos(PH),sa*st*np.sin(PH),sa*np.cos(T)],axis=-1).reshape(-1,4)
WI21=qc(Wq21)
P("")
P("=== 2+1D (108-pt grid, GL 768) ===")
P("%-6s %-18s %-16s"%("beta","lambda0","m"))
for beta in (1.0,2.0):
    K=np.zeros((NP21,NP21))
    for k in range(NP21):
        acc=np.zeros((Wq21.shape[0],NP21))
        for l in range(2):
            acc+=retr(qm(qm(qm(Wq21,([U0,U1][l])[k]),WI21)[:,None,:],Vc21[l][None,:,:]))
        K[k,:]=Ww21@np.exp(beta*acc)
    K=0.5*(K+K.T)
    Mf=np.exp(-beta/2.0*S21)
    At=sw21[:,None]*Mf[:,None]*K*Mf[None,:]*sw21[None,:]; At=0.5*(At+At.T)
    nrm=np.abs(At).max()
    ev=np.linalg.eigvalsh(At/nrm)[::-1]*nrm
    P("%-6.1f %-18.8e %-16.10f"%(beta,ev[0],-np.log(ev[1]/ev[0])))
# ---------- 3+1D: 324-pt grid ----------
nth=3; nps=2; nph=3
thv=(np.arange(nth)+0.5)*np.pi/nth; eth=np.concatenate([[0],(thv[:-1]+thv[1:])/2,[np.pi]])
psv=(np.arange(nps)+0.5)*np.pi/nps; eps_=np.concatenate([[0],(psv[:-1]+psv[1:])/2,[np.pi]])
phv=(np.arange(nph)+0.5)*2*np.pi/nph
wt=np.array([Ith(eth[j],eth[j+1]) for j in range(nth)])
wp=np.array([Ips(eps_[j],eps_[j+1]) for j in range(nps)])
pts3=[]; wts3=[]
for i0 in range(nth):
    for i1 in range(nth):
        for i2 in range(nth):
            for p1 in range(nps):
                for p2 in range(nps):
                    for k in range(nph):
                        pts3.append((thv[i0],thv[i1],thv[i2],psv[p1],psv[p2],phv[k]))
                        wts3.append(wt[i0]*wt[i1]*wt[i2]*wp[p1]*wp[p2]/nph)
pts3=np.array(pts3); wts3=np.array(wts3); wts3=wts3/wts3.sum()
NP31=len(pts3)
U=np.zeros((3,NP31,4))
for idx,(a_,b_,c_,p1,p2,ph) in enumerate(pts3):
    U[0,idx]=[np.cos(a_),0,0,np.sin(a_)]
    U[1,idx]=[np.cos(b_),np.sin(b_)*np.sin(p1),0,np.sin(b_)*np.cos(p1)]
    U[2,idx]=[np.cos(c_),np.sin(c_)*np.sin(p2)*np.cos(ph),np.sin(c_)*np.sin(p2)*np.sin(ph),np.sin(c_)*np.cos(p2)]
Vc31=[qc(U[i]) for i in range(3)]
coms31=[retr(qm(U[i],U[j])) for (i,j) in itertools.combinations(range(3),2)]
S31=np.zeros(NP31)
for ci in coms31: S31+=1.0-ci/2.0     # CORRECT
sw31=np.sqrt(wts3)
nc3,nt3,nph3=10,10,14
c3,wc3=gl_nodes(nc3); wc3=wc3*np.sqrt(np.maximum(1-c3*c3,0.0))
ct3,wt3=gl_nodes(nt3)
ph3=(np.arange(nph3)+0.5)*2*np.pi/nph3
A3,T3,PH3=np.meshgrid(np.arccos(c3),np.arccos(ct3),ph3,indexing='ij')
Ww31=(wc3[:,None,None]*wt3[None,:,None]*np.full((nc3,nt3,nph3),2*np.pi/nph3)).reshape(-1)/(2*np.pi**2)
sa3=np.sin(A3); st3=np.sin(T3)
Wq31=np.stack([np.cos(A3),sa3*st3*np.cos(PH3),sa3*st3*np.sin(PH3),sa3*np.cos(T3)],axis=-1).reshape(-1,4)
WI31=qc(Wq31)
P("")
P("=== 3+1D (324-pt grid, GL 1400) ===")
P("%-6s %-18s %-16s"%("beta","lambda0","m"))
for beta in (2.0,):
    K=np.zeros((NP31,NP31))
    for k in range(NP31):
        acc=np.zeros((Wq31.shape[0],NP31))
        for l in range(3):
            acc+=retr(qm(qm(qm(Wq31,U[l][k]),WI31)[:,None,:],Vc31[l][None,:,:]))
        K[k,:]=Ww31@np.exp(beta*acc)
    K=0.5*(K+K.T)
    Mf=np.exp(-beta/2.0*S31)
    At=sw31[:,None]*Mf[:,None]*K*Mf[None,:]*sw31[None,:]; At=0.5*(At+At.T)
    nrm=np.abs(At).max()
    ev=np.linalg.eigvalsh(At/nrm)[::-1]*nrm
    m=-np.log(ev[1]/ev[0])
    P("%-6.1f %-18.8e %-16.10f"%(beta,ev[0],m))
    P("  M_corr = %.6f"%(m*np.exp(2.6917064*beta)*beta**(-0.421489)))
P("")
P("  total %.0fs"%(time.time()-t0))
OUT.close()
