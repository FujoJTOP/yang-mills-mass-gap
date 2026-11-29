import numpy as np, io, sys, time
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_21d_full_correct.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
t0=time.time()
P("dimcheck (CLAUDE.md 7.7): continuous SU(2) ; d_s=2, L=1 -> NL_space=2 ; plaq=C(2,2)*1^2=1 ; tp=2  => TRUE 2+1D")
P("  CORRECT S = 1 - c/2 (c DIRECT) ; 2+1D full beta scan ; a=1 so M=m directly")
P("EST PEAK: ~0.2 GB")
def qm(p,r):
    s=p[...,0]*r[...,0]-np.sum(p[...,1:]*r[...,1:],axis=-1)
    v=p[...,0:1]*r[...,1:]+r[...,0:1]*p[...,1:]+np.cross(p[...,1:],r[...,1:])
    return np.concatenate([s[...,None],v],axis=-1)
def qc(q): return np.concatenate([q[...,0:1],-q[...,1:]],axis=-1)
def retr(q): return 2*q[...,0]
def gl_nodes(n):
    return np.polynomial.legendre.leggauss(n)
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
NP=len(pts)
def rep(a,b,c):
    th0=np.arccos(np.clip(a/2,-1,1)); th1=np.arccos(np.clip(b/2,-1,1))
    s0=np.sin(th0); s1=np.sin(th1); den=s0*s1
    psi=0.0 if den<1e-9 else np.arccos(np.clip((np.cos(th0)*np.cos(th1)-c/2.0)/den,-1,1))
    return (np.array([np.cos(th0),0,0,s0]), np.array([np.cos(th1),s1*np.sin(psi),0,s1*np.cos(psi)]))
U0=np.array([rep(*p)[0] for p in pts]); U1=np.array([rep(*p)[1] for p in pts])
Vc=[qc(U0),qc(U1)]
S=1.0-retr(qm(U0,U1))/2.0
sw=np.sqrt(wts)
c8,wc8=gl_nodes(8); wc8=wc8*np.sqrt(np.maximum(1-c8*c8,0.0))
ct8,wt8=gl_nodes(8)
ph8=(np.arange(12)+0.5)*2*np.pi/12
A,T,PH=np.meshgrid(np.arccos(c8),np.arccos(ct8),ph8,indexing='ij')
Ww=(wc8[:,None,None]*wt8[None,:,None]*np.full((8,8,12),2*np.pi/12)).reshape(-1)/(2*np.pi**2)
sa=np.sin(A); st=np.sin(T)
Wq=np.stack([np.cos(A),sa*st*np.cos(PH),sa*st*np.sin(PH),sa*np.cos(T)],axis=-1).reshape(-1,4)
WI=qc(Wq)
P("")
P("%-8s %-18s %-16s"%("beta","lambda0","m (=M, a=1)"))
for beta in (1.0,2.0,4.0,8.0,16.0):
    K=np.zeros((NP,NP))
    for k in range(NP):
        acc=np.zeros((Wq.shape[0],NP))
        for l in range(2):
            acc+=retr(qm(qm(qm(Wq,([U0,U1][l])[k]),WI)[:,None,:],Vc[l][None,:,:]))
        K[k,:]=Ww@np.exp(beta*acc)
    K=0.5*(K+K.T)
    Mf=np.exp(-beta/2.0*S)
    At=sw[:,None]*Mf[:,None]*K*Mf[None,:]*sw[None,:]; At=0.5*(At+At.T)
    nrm=np.abs(At).max()
    ev=np.linalg.eigvalsh(At/nrm)[::-1]*nrm
    P("%-8.1f %-18.8e %-16.10f"%(beta,ev[0],-np.log(ev[1]/ev[0])))
P("")
P("  total %.0fs"%(time.time()-t0))
OUT.close()
