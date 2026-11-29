import numpy as np, io, sys, time
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_adaptive_psi.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
tstart=time.time()
P("dimcheck (CLAUDE.md 7.7): continuous SU(2), d_s=2, L=1 -> NL=2, plaq=1, tp=2 => 2+1D (NOT 4D)")
P("EST PEAK: ~0.5 GB")
rng=np.random.default_rng(31337)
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
nt=4; J=6; pw=3
thv=(np.arange(nt)+0.5)*np.pi/nt
base=[ (np.pi/2.0)*( (j/J)**pw ) for j in range(1,J+1) ]
psv=sorted(set([b for b in base]+[np.pi-b for b in base]))
psv=np.array(psv)
edges_psi=np.concatenate([[0.0],(psv[:-1]+psv[1:])/2.0,[np.pi]])
edges_th=np.concatenate([[0.0],(thv[:-1]+thv[1:])/2.0,[np.pi]])
P("  psi nodes: %s"%np.array2string(psv,precision=5,max_line_width=200))
P("  psi nodes symmetric about pi/2 : %s"%bool(np.allclose(psv+psv[::-1],np.pi)))
P("  min psi = %.3e ; needed scale 1/sqrt(beta) at beta=8 is %.3f"%(psv[0],1/np.sqrt(8)))
pts=[]; wts=[]
for i0,t0 in enumerate(thv):
    w0=(np.cos(edges_th[i0])-np.cos(edges_th[i0+1]))    # = int sin t dt (unnormalised)
    for i1,t1 in enumerate(thv):
        w1=(np.cos(edges_th[i1])-np.cos(edges_th[i1+1]))
        for ip,ps in enumerate(psv):
            wp=(np.cos(edges_psi[ip])-np.cos(edges_psi[ip+1]))
            pts.append((t0,t1,ps)); wts.append(w0*w1*wp)
pts=np.array(pts); wts=np.array(wts)
P("  #points = %d ; sum w = %.8f (should be 2/pi^2*... ~ 1)"%(len(pts),wts.sum()*(2/np.pi**2)))
wts=wts/wts.sum()      # normalise
P("  normalised ; min weight/max weight = %.2e"%((wts.min()/wts.max())))
REP=[]
for (t0,t1,ps) in pts:
    REP.append((np.array([np.cos(t0),0,0,np.sin(t0)]),
                np.array([np.cos(t1),np.sin(t1)*np.sin(ps),0,np.sin(t1)*np.cos(ps)])))
U0=np.array([r[0] for r in REP]); U1=np.array([r[1] for r in REP])
V0c=qc(U0); V1c=qc(U1)
a=2*U0[:,0]; b=2*U1[:,0]; c=retr(qm(U0,U1))
def retr_comm(a,b,c):
    a0=a/2.0; b0=b/2.0; A=1-a*a/4.0; B=1-b*b/4.0; x=a0*b0-c/2.0
    return 2.0*(c*c/4.0+2*a0*b0*x+a0*a0*B+b0*b0*A-A*B+x*x)
com=retr_comm(a,b,c)
P("  grid: ReTr[U0,U1] in [%.6f, %.6f] ; flat points (>1.999): %d"%(com.min(),com.max(),int((com>1.999).sum())))
NP=len(pts)
B0=np.array([qm(qm(W,U0[i]),WI) for i in range(NP)])
B1=np.array([qm(qm(W,U1[i]),WI) for i in range(NP)])
P("  precompute %.0fs"%(time.time()-tstart))
P("")
P("%-6s %-14s %-14s %-14s %-10s %-10s"%("beta","lambda0","mu_eps","ratio","m_phys","time"))
for beta in (1.0,2.0,4.0,8.0):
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
    l0=top(0.5*(np.eye(NP)+Pm)); l1=top(0.5*(np.eye(NP)-Pm))
    P("%-6.2f %-14.8e %-14.8e %-14.8e %-10.6f %-10.0fs"%(beta,l0,l1,l1/l0,-np.log(l1/l0),time.time()-tstart))
OUT.close()
