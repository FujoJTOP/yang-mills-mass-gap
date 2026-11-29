import numpy as np, io, sys, time
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_psi_resolution_study.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
tstart=time.time()
P("dimcheck (CLAUDE.md 7.7): continuous SU(2), d_s=2, L=1 -> NL=2, plaq=1, tp=2 => 2+1D (NOT 4D)")
P("EST PEAK: ~0.8 GB")
P("  RESOLUTION STUDY in the (theta_0,theta_1,psi) parametrisation, weights int sin^2 / int sin.")
rng=np.random.default_rng(555)
def rand_su2(n):
    th=rng.uniform(0,np.pi,int(30*n)+50)
    th=th[np.sin(th)**2>rng.uniform(0,1,len(th))][:n]
    k=len(th); ph=2*np.pi*rng.random(k); ct=2*rng.random(k)-1; st=np.sqrt(1-ct**2)
    return np.stack([np.cos(th),np.sin(th)*st*np.cos(ph),np.sin(th)*st*np.sin(ph),np.sin(th)*ct],axis=1)
NW=1200
W=rand_su2(NW); WI=np.concatenate([W[:,0:1],-W[:,1:]],axis=1)
def qm(p,r):
    s=p[...,0]*r[...,0]-np.sum(p[...,1:]*r[...,1:],axis=-1)
    v=p[...,0:1]*r[...,1:]+r[...,0:1]*p[...,1:]+np.cross(p[...,1:],r[...,1:])
    return np.concatenate([s[...,None],v],axis=-1)
def qc(q): return np.concatenate([q[...,0:1],-q[...,1:]],axis=-1)
def retr(q): return 2*q[...,0]
def Ith(a,b): return 0.5*((b-a)-(np.sin(2*b)-np.sin(2*a))/2.0)
def Ips(a,b): return np.cos(a)-np.cos(b)
def run(nt,J,pw,beta):
    thv=(np.arange(nt)+0.5)*np.pi/nt
    eth=np.concatenate([[0.0],(thv[:-1]+thv[1:])/2.0,[np.pi]])
    base=[(np.pi/2.0)*((j/J)**pw) for j in range(1,J+1)]
    psv=np.array(sorted(set([b for b in base]+[np.pi-b for b in base])))
    eps=np.concatenate([[0.0],(psv[:-1]+psv[1:])/2.0,[np.pi]])
    pts=[]; wts=[]
    for i0,t0 in enumerate(thv):
        w0=Ith(eth[i0],eth[i0+1])
        for i1,t1 in enumerate(thv):
            w1=Ith(eth[i1],eth[i1+1])
            for ip,ps in enumerate(psv):
                pts.append((t0,t1,ps)); wts.append(w0*w1*Ips(eps[ip],eps[ip+1]))
    pts=np.array(pts); wts=np.array(wts)*(2/np.pi**2); wts=wts/wts.sum()
    NP=len(pts)
    U0=np.array([[np.cos(t0),0,0,np.sin(t0)] for (t0,t1,ps) in pts])
    U1=np.array([[np.cos(t1),np.sin(t1)*np.sin(ps),0,np.sin(t1)*np.cos(ps)] for (t0,t1,ps) in pts])
    V0c=qc(U0); V1c=qc(U1)
    a=2*U0[:,0]; b=2*U1[:,0]; c=retr(qm(U0,U1))
    def rc(a,b,c):
        a0=a/2.0; b0=b/2.0; A=1-a*a/4.0; B=1-b*b/4.0; x=a0*b0-c/2.0
        return 2.0*(c*c/4.0+2*a0*b0*x+a0*a0*B+b0*b0*A-A*B+x*x)
    com=rc(a,b,c)
    B0=np.array([qm(qm(W,U0[i]),WI) for i in range(NP)])
    B1=np.array([qm(qm(W,U1[i]),WI) for i in range(NP)])
    K=np.zeros((NP,NP))
    for i in range(NP):
        D0=qm(B0[i][:,None,:],V0c[None,:,:]); D1=qm(B1[i][:,None,:],V1c[None,:,:])
        K[i,:]=np.mean(np.exp(beta*(retr(D0)+retr(D1))),axis=0)
    Mf=np.exp(-beta/2.0*(1-com/2.0))
    A=(Mf[:,None]*K*Mf[None,:])*wts[None,:]
    key=np.stack([a,b,c],axis=1); tgt=np.stack([-a,-b,c],axis=1)
    perm=np.array([int(np.argmin(np.abs(key-tgt[i]).sum(axis=1))) for i in range(NP)])
    Pm=np.zeros((NP,NP)); Pm[np.arange(NP),perm]=1.0
    def top(P):
        Z=P@A@P; return float(np.linalg.eigvals(Z).real.max())
    return top(0.5*(np.eye(NP)+Pm)),top(0.5*(np.eye(NP)-Pm)),NP,com.min(),com.max()
P("")
P("%-6s %-5s %-5s %-5s %-14s %-14s %-10s %-10s"%("beta","nt","J","pts","lambda0","mu_eps","m_phys","ReTr range"))
for beta in (1.0,2.0):
    res={}
    for (nt,J) in [(4,6),(6,10)]:
        l0,l1,NP,cmin,cmax=run(nt,J,3,beta)
        m=-np.log(l1/l0); res[(nt,J)]=m
        P("%-6.2f %-5d %-5d %-5d %-14.8e %-14.8e %-10.6f [%.3f,%.4f]"%(beta,nt,J,NP,l0,l1,m,cmin,cmax))
    a=res[(4,6)]; b=res[(6,10)]
    P("        => resolution spread: %.6f vs %.6f  (%.1f%%)"%(a,b,100*abs(a-b)/abs(b)))
P("")
P("  total %.0fs"%(time.time()-tstart))
OUT.close()
