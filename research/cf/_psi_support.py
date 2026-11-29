import numpy as np, io, sys, time
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_psi_support.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
t0=time.time()
P("dimcheck (CLAUDE.md 7.7): continuous SU(2), d_s=2, L=1 -> NL=2, plaq=1, tp=2 => 2+1D (NOT 4D)")
P("  DIAGNOSTIC: where does the ground-state vector live in psi ?")
P("  saddle prediction (CF214): psi_* ~ 1/sqrt(beta*A) ; A in [0.009,1.74] (CF219)")
P("EST PEAK: ~1.2 GB")
rng=np.random.default_rng(2024)
def rand_su2(n):
    th=rng.uniform(0,np.pi,int(30*n)+50)
    th=th[np.sin(th)**2>rng.uniform(0,1,len(th))][:n]
    k=len(th); ph=2*np.pi*rng.random(k); ct=2*rng.random(k)-1; st=np.sqrt(1-ct**2)
    return np.stack([np.cos(th),np.sin(th)*st*np.cos(ph),np.sin(th)*st*np.sin(ph),np.sin(th)*ct],axis=1)
def qm(p,r):
    s=p[...,0]*r[...,0]-np.sum(p[...,1:]*r[...,1:],axis=-1)
    v=p[...,0:1]*r[...,1:]+r[...,0:1]*p[...,1:]+np.cross(p[...,1:],r[...,1:])
    return np.concatenate([s[...,None],v],axis=-1)
def qc(q): return np.concatenate([q[...,0:1],-q[...,1:]],axis=-1)
def retr(q): return 2*q[...,0]
def Ith(a,b): return 0.5*((b-a)-(np.sin(2*b)-np.sin(2*a))/2.0)
def Ips(a,b): return np.cos(a)-np.cos(b)
def rc(a,b,c):
    a0=a/2.0; b0=b/2.0; A=1-a*a/4.0; B=1-b*b/4.0; x=a0*b0-c/2.0
    return 2.0*(c*c/4.0+2*a0*b0*x+a0*a0*B+b0*b0*A-A*B+x*x)
nt=6; J=10; pw=3
thv=(np.arange(nt)+0.5)*np.pi/nt
eth=np.concatenate([[0.0],(thv[:-1]+thv[1:])/2.0,[np.pi]])
base=[(np.pi/2.0)*((j/J)**pw) for j in range(1,J+1)]
psv=np.array(sorted(set([b for b in base]+[np.pi-b for b in base])))
eps_=np.concatenate([[0.0],(psv[:-1]+psv[1:])/2.0,[np.pi]])
pts=[]; wts=[]
for i0 in range(nt):
    w0=Ith(eth[i0],eth[i0+1])
    for i1 in range(nt):
        w1=Ith(eth[i1],eth[i1+1])
        for ip in range(len(psv)):
            pts.append((thv[i0],thv[i1],psv[ip])); wts.append(w0*w1*Ips(eps_[ip],eps_[ip+1]))
pts=np.array(pts); wts=np.array(wts)*(2/np.pi**2); wts=wts/wts.sum()
NP=len(pts)
U0=np.array([[np.cos(p[0]),0,0,np.sin(p[0])] for p in pts])
U1=np.array([[np.cos(p[1]),np.sin(p[1])*np.sin(p[2]),0,np.sin(p[1])*np.cos(p[2])] for p in pts])
V0c=qc(U0); V1c=qc(U1)
a=2*U0[:,0]; b=2*U1[:,0]; c=retr(qm(U0,U1))
com=rc(a,b,c)
Acoef=np.maximum(com*0+1.0,0)  # placeholder
# A(theta) = coefficient of psi^2 in S : compute from the grid (psi small)
Av=np.array([ (1.0-rc(2*np.cos(p[0]),2*np.cos(p[1]),
                       2*(np.cos(p[0])*np.cos(p[1])-np.sin(p[0])*np.sin(p[1])*np.cos(0.02)))/2.0)/0.02**2
              for p in pts])
Av=np.maximum(Av,1e-4)
psi=pts[:,2]
NW=300
W=rand_su2(NW); WI=qc(W)
B0=np.array([qm(qm(W,U0[i]),WI) for i in range(NP)])
B1=np.array([qm(qm(W,U1[i]),WI) for i in range(NP)])
P("")
P("%-6s %-14s %-14s %-14s %-14s %-16s"%("beta","lambda0","<psi>","sqrt(<psi^2>)","<A>","1/sqrt(beta<A>)"))
for beta in (1.0,2.0,4.0):
    K=np.zeros((NP,NP))
    for i in range(NP):
        D0=qm(B0[i][:,None,:],V0c[None,:,:]); D1=qm(B1[i][:,None,:],V1c[None,:,:])
        K[i,:]=np.mean(np.exp(beta*(retr(D0)+retr(D1))),axis=0)
    Mf=np.exp(-beta/2.0*(1-com/2.0))
    A=(Mf[:,None]*K*Mf[None,:])*wts[None,:]
    ev,V=np.linalg.eig(A); o=np.argsort(ev.real)[::-1]; ev=ev.real[o]; V=V[:,o].real
    v0=V[:,0]
    # the physical weight for the eigenvector of the symmetric operator on L^2(dU):
    # A is K W with W the measure weights, so the eigvec of the symmetric part is v0*sqrt(w)
    g=np.abs(v0)**2*wts
    g=g/g.sum()
    pm=float(g@psi); ps2=float(np.sqrt(g@(psi**2)))
    Am=float(g@Av)
    P("%-6.2f %-14.6e %-14.6f %-14.6f %-14.6f %-16.4f"%(beta,ev[0],pm,ps2,Am,1.0/np.sqrt(beta*Am)))
P("")
P("  total %.0fs"%(time.time()-t0))
OUT.close()
