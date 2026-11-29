import numpy as np, io, sys, time
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_collatz_wielandt.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
t0=time.time()
P("dimcheck (CLAUDE.md 7.7): continuous SU(2), d_s=2, L=1 -> NL=2, plaq=1, tp=2 => 2+1D (NOT 4D)")
P("EST PEAK: ~1.0 GB")
rng=np.random.default_rng(616)
def qm(p,r):
    s=p[...,0]*r[...,0]-np.sum(p[...,1:]*r[...,1:],axis=-1)
    v=p[...,0:1]*r[...,1:]+r[...,0:1]*p[...,1:]+np.cross(p[...,1:],r[...,1:])
    return np.concatenate([s[...,None],v],axis=-1)
def qc(q): return np.concatenate([q[...,0:1],-q[...,1:]],axis=-1)
def retr(q): return 2*q[...,0]
def rand_su2(n):
    th=rng.uniform(0,np.pi,int(30*n)+50)
    th=th[np.sin(th)**2>rng.uniform(0,1,len(th))][:n]
    k=len(th); ph=2*np.pi*rng.random(k); ct=2*rng.random(k)-1; st=np.sqrt(1-ct**2)
    return np.stack([np.cos(th),np.sin(th)*st*np.cos(ph),np.sin(th)*st*np.sin(ph),np.sin(th)*ct],axis=1)
def Uof(t0_,t1_,ps):
    U0=np.stack([np.cos(t0_),np.zeros_like(t0_),np.zeros_like(t0_),np.sin(t0_)],axis=-1)
    U1=np.stack([np.cos(t1_),np.sin(t1_)*np.sin(ps),np.zeros_like(t0_),np.sin(t1_)*np.cos(ps)],axis=-1)
    return U0,U1
def S1(t0_,t1_,ps):
    U0,U1=Uof(t0_,t1_,ps)
    c=retr(qm(U0,U1)); a=2*U0[:,0]; b=2*U1[:,0]
    a0=a/2;b0=b/2;A=1-a*a/4;B=1-b*b/4;x=a0*b0-c/2
    return 1.0-(2*(c*c/4+2*a0*b0*x+a0*a0*B+b0*b0*A-A*B+x*x))/2.0
NU=40; NV=5000; NW=100
w=rand_su2(NW)
P("  NU=%d fixed U's, each with NV=%d V-samples ; N_w=%d"%(NU,NV,NW))
P("")
P("%-6s %-16s %-16s %-14s"%("beta","min_U int T","max_U int T","(bound = ln) "))
for beta in (1.0,2.0):
    rows=[]
    for iu in range(NU):
        t0u,t1u,psu=(np.arccos(2*rng.random()-1),np.arccos(2*rng.random()-1),np.arccos(2*rng.random()-1))
        U0,U1=Uof(np.array([t0u]),np.array([t1u]),np.array([psu]))
        MfU=float(np.exp(-beta/2.0*S1(np.array([t0u]),np.array([t1u]),np.array([psu]))[0]))
        t0v,t1v,psv=(np.arccos(2*rng.random(NV)-1),np.arccos(2*rng.random(NV)-1),np.arccos(2*rng.random(NV)-1))
        V0,V1=Uof(t0v,t1v,psv)
        MfV=np.exp(-beta/2.0*S1(t0v,t1v,psv))
        acc=np.zeros((NV,NW))
        for (X,Y) in ((U0,V0),(U1,V1)):
            A=qm(qm(w[None,:,:],X[:,None,:]),qc(w)[None,:,:])
            acc+=retr(qm(A,qc(Y)[:,:,None].transpose(0,2,1) if False else qc(Y)[:,None,:]))
        KV=np.mean(np.exp(beta*acc),axis=1)
        rows.append(MfU*float(np.mean(MfV*KV)))
    rows=np.array(rows)
    P("%-6.2f %-16.6e %-16.6e %-14s"%(beta,rows.min(),rows.max(),"needs mu_eps bound"))
P("")
P("  lambda_0 reference: CF210 beta=1 -> 1.4005 ; beta=2 -> 9.963")
P("  total %.0fs"%(time.time()-t0))
OUT.close()

