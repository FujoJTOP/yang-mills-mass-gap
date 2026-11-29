import numpy as np, io, sys, time
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_beta4_check.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
t0=time.time()
P("dimcheck (CLAUDE.md 7.7): continuous SU(2), d_s=2, L=1 -> NL=2, plaq=1, tp=2 => 2+1D (NOT 4D)")
P("EST PEAK: ~0.7 GB")
rng=np.random.default_rng(818)
def rand_su2(n):
    th=rng.uniform(0,np.pi,int(30*n)+50)
    th=th[np.sin(th)**2>rng.uniform(0,1,len(th))][:n]
    k=len(th); ph=2*np.pi*rng.random(k); ct=2*rng.random(k)-1; st=np.sqrt(1-ct**2)
    return np.stack([np.cos(th),np.sin(th)*st*np.cos(ph),np.sin(th)*st*np.sin(ph),np.sin(th)*ct],axis=1)
NW=600
W=rand_su2(NW); WI=np.concatenate([W[:,0:1],-W[:,1:]],axis=1)
def qm(p,r):
    s=p[...,0]*r[...,0]-np.sum(p[...,1:]*r[...,1:],axis=-1)
    v=p[...,0:1]*r[...,1:]+r[...,0:1]*p[...,1:]+np.cross(p[...,1:],r[...,1:])
    return np.concatenate([s[...,None],v],axis=-1)
def qc(q): return np.concatenate([q[...,0:1],-q[...,1:]],axis=-1)
def retr(q): return 2*q[...,0]
def Ith(a,b): return 0.5*((b-a)-(np.sin(2*b)-np.sin(2*a))/2.0)
def Ips(a,b): return np.cos(a)-np.cos(b)
nt=5; J=8; pw=3
thv=(np.arange(nt)+0.5)*np.pi/nt
eth=np.concatenate([[0.0],(thv[:-1]+thv[1:])/2.0,[np.pi]])
base=[(np.pi/2.0)*((j/J)**pw) for j in range(1,J+1)]
psv=np.array(sorted(set([b for b in base]+[np.pi-b for b in base])))
eps=np.concatenate([[0.0],(psv[:-1]+psv[1:])/2.0,[np.pi]])
P("  psi nodes: %s"%np.array2string(psv,precision=4,max_line_width=200))
P("  nodes below 0.5 : %d  (need ~1/sqrt(4)=0.5 for beta=4)"%int((psv<0.5).sum()))
pts=[]; wts=[]
for i0,t_0 in enumerate(thv):
    w0=Ith(eth[i0],eth[i0+1])
    for i1,t_1 in enumerate(thv):
        w1=Ith(eth[i1],eth[i1+1])
        for ip,ps in enumerate(psv):
            pts.append((t_0,t_1,ps)); wts.append(w0*w1*Ips(eps[ip],eps[ip+1]))
pts=np.array(pts); wts=np.array(wts)*(2/np.pi**2); wts=wts/wts.sum()
NP=len(pts)
P("  #points=%d ; sum w=%.10f"%(NP,wts.sum()))
U0=np.array([[np.cos(p[0]),0,0,np.sin(p[0])] for p in pts])
U1=np.array([[np.cos(p[1]),np.sin(p[1])*np.sin(p[2]),0,np.sin(p[1])*np.cos(p[2])] for p in pts])
V0c=qc(U0); V1c=qc(U1)
a=2*U0[:,0]; b=2*U1[:,0]; c=retr(qm(U0,U1))
def rc(a,b,c):
    a0=a/2.0; b0=b/2.0; A=1-a*a/4.0; B=1-b*b/4.0; x=a0*b0-c/2.0
    return 2.0*(c*c/4.0+2*a0*b0*x+a0*a0*B+b0*b0*A-A*B+x*x)
com=rc(a,b,c)
B0=np.array([qm(qm(W,U0[i]),WI) for i in range(NP)])
B1=np.array([qm(qm(W,U1[i]),WI) for i in range(NP)])
P("  ReTr[U0,U1] range [%.6f, %.6f] ; flat pts %d"%(com.min(),com.max(),int((com>1.999).sum())))
P("")
P("%-6s %-14s %-14s %-14s %-10s"%("beta","lambda0","mu_eps","ratio","m_phys"))
res={}
for beta in (2.0,4.0,8.0):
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
    m=-np.log(l1/l0); res[beta]=m
    P("%-6.2f %-14.8e %-14.8e %-14.8e %-10.6f   [%.0fs]"%(beta,l0,l1,l1/l0,m,time.time()-t0))
P("")
P("=== local exponent d ln m / d ln beta ===")
ks=sorted(res)
for i in range(len(ks)-1):
    kk=(np.log(res[ks[i]])-np.log(res[ks[i+1]]))/(np.log(ks[i+1])-np.log(ks[i]))
    P("   beta %.1f -> %.1f :  k_eff = %.4f"%(ks[i],ks[i+1],kk))
P("   (d_s = 2 ; CF211 gave k_eff = 1.987 for beta 1->2)")
OUT.close()
