import numpy as np, io, sys, time
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_lowbeta_truespec.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
t0=time.time()
P("dimcheck (CLAUDE.md 7.7): continuous SU(2), d_s=2, L=1 -> NL=2, plaq=1, tp=2 => 2+1D (NOT 4D)")
P("  low-beta check: m = -ln(lambda_1/lambda_0) with the TRUE spectrum (no sectors)")
P("  compare with CF211's sector-based values m(0.25)=1.986931, m(0.50)=1.272388, m(1)=0.606084")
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
NP=len(pts); P("  grid %d points"%NP)
U0=np.array([[np.cos(p[0]),0,0,np.sin(p[0])] for p in pts])
U1=np.array([[np.cos(p[1]),np.sin(p[1])*np.sin(p[2]),0,np.sin(p[1])*np.cos(p[2])] for p in pts])
V0c=qc(U0); V1c=qc(U1)
a=2*U0[:,0]; b=2*U1[:,0]; c=retr(qm(U0,U1))
def rc(a,b,c):
    a0=a/2.0; b0=b/2.0; A=1-a*a/4.0; B=1-b*b/4.0; x=a0*b0-c/2.0
    return 2.0*(c*c/4.0+2*a0*b0*x+a0*a0*B+b0*b0*A-A*B+x*x)
com=rc(a,b,c)
NW=200
W=rand_su2(NW); WI=qc(W)
B0=np.array([qm(qm(W,U0[i]),WI) for i in range(NP)])
B1=np.array([qm(qm(W,U1[i]),WI) for i in range(NP)])
P("")
P("%-8s %-14s %-14s %-14s %-12s %-14s"%("beta","lambda0","lambda1","ratio","m_true","m_sector(CF211)"))
for beta,ref in ((0.25,1.986931),(0.50,1.272388),(1.00,0.606084)):
    K=np.zeros((NP,NP))
    for i in range(NP):
        D0=qm(B0[i][:,None,:],V0c[None,:,:]); D1=qm(B1[i][:,None,:],V1c[None,:,:])
        K[i,:]=np.mean(np.exp(beta*(retr(D0)+retr(D1))),axis=0)
    Mf=np.exp(-beta/2.0*(1-com/2.0))
    A=(Mf[:,None]*K*Mf[None,:])*wts[None,:]
    ev=np.sort(np.linalg.eigvals(A).real)[::-1]
    l0,l1=float(ev[0]),float(ev[1])
    P("%-8.2f %-14.8e %-14.8e %-14.8e %-12.6f %-14.6f"%(beta,l0,l1,l1/l0,-np.log(l1/l0),ref))
P("")
P("  note: CF211 used the (a,b,c) grid with the SECTOR definition; here the full spectrum.")
P("  total %.0fs"%(time.time()-t0))
OUT.close()
