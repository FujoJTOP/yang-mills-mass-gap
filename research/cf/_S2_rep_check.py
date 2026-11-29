import numpy as np, io, sys, time
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_S2_rep_check.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
t0=time.time()
P("dimcheck (CLAUDE.md 7.7): continuous SU(2), d_s=2, L=1 -> NL=2, plaq=1, tp=2 => 2+1D (NOT 4D)")
P("  TEST: is T invariant under the link swap U_0 <-> U_1 ?  (space-direction permutation, group S_2)")
P("  and: does the first-excited pair transform as the SIGN representation of S_2 ?")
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
idx={}; pts=[]; wts=[]
for i0 in range(nt):
    w0=Ith(eth[i0],eth[i0+1])
    for i1 in range(nt):
        w1=Ith(eth[i1],eth[i1+1])
        for ip in range(len(psv)):
            idx[(i0,i1,ip)]=len(pts)
            pts.append((thv[i0],thv[i1],psv[ip])); wts.append(w0*w1*Ips(eps_[ip],eps_[ip+1]))
pts=np.array(pts); wts=np.array(wts)*(2/np.pi**2); wts=wts/wts.sum()
NP=len(pts); P("  grid %d points"%NP)
# swap permutation: (i0,i1,ip) -> (i1,i0,ip)
perm=np.array([idx[(i1,i0,ip)] for (i0,i1,ip) in [(a,b,c) for a in range(nt) for b in range(nt) for c in range(len(psv))]])
Pm=np.zeros((NP,NP)); Pm[np.arange(NP),perm]=1.0
U0=np.array([[np.cos(p[0]),0,0,np.sin(p[0])] for p in pts])
U1=np.array([[np.cos(p[1]),np.sin(p[1])*np.sin(p[2]),0,np.sin(p[1])*np.cos(p[2])] for p in pts])
# check: swapping U0,U1 corresponds to the grid permutation
Us0=U0[perm]; Us1=U1[perm]
P("  check: U0[perm] equals U1 ?  max|U0p-U1| = %.2e"%np.max(np.abs(Us0-U1)))
P("         U1[perm] equals U0 ?  max|U1p-U0| = %.2e"%np.max(np.abs(Us1-U0)))
V0c=qc(U0); V1c=qc(U1)
a=2*U0[:,0]; b=2*U1[:,0]; c=retr(qm(U0,U1))
def rc(a,b,c):
    a0=a/2.0; b0=b/2.0; A=1-a*a/4.0; B=1-b*b/4.0; x=a0*b0-c/2.0
    return 2.0*(c*c/4.0+2*a0*b0*x+a0*a0*B+b0*b0*A-A*B+x*x)
com=rc(a,b,c)
NW=300
W=rand_su2(NW); WI=qc(W)
B0=np.array([qm(qm(W,U0[i]),WI) for i in range(NP)])
B1=np.array([qm(qm(W,U1[i]),WI) for i in range(NP)])
for beta in (1.0,2.0):
    K=np.zeros((NP,NP))
    for i in range(NP):
        D0=qm(B0[i][:,None,:],V0c[None,:,:]); D1=qm(B1[i][:,None,:],V1c[None,:,:])
        K[i,:]=np.mean(np.exp(beta*(retr(D0)+retr(D1))),axis=0)
    Mf=np.exp(-beta/2.0*(1-com/2.0))
    A=(Mf[:,None]*K*Mf[None,:])*wts[None,:]
    ev,V=np.linalg.eig(A)
    o=np.argsort(ev.real)[::-1]; ev=ev.real[o]; V=V[:,o].real
    P("")
    P("=== beta=%.2f ==="%beta)
    # commutator check: A @ Pm vs Pm @ A
    P("   ||[A,Pm]||/||A|| = %.3e"%((np.linalg.norm(A@Pm-Pm@A)/np.linalg.norm(A))))
    # representation of the swap on the first-excited cluster
    for lo,hi in [(1,3),(1,2),(3,5)]:
        sub=V[:,lo:hi]
        # orthonormalise in the A-inner product? use the plain Gram (non-orthonormal basis)
        G=sub.T@ (wts[:,None]*sub)
        Gi=np.linalg.pinv(G)
        Rm=Gi@(sub.T@(wts[:,None]*(Pm@sub)))
        e=np.linalg.eigvals(Rm)
        P("   cluster lambda_%d..%d : swap-rep eigenvalues %s"%(lo,hi-1,np.array2string(e,precision=5)))
        P("        trace = %.6f  (trivial rep: +2 ; sign rep: -2)"%np.trace(Rm))
P("")
P("  total %.0fs"%(time.time()-t0))
OUT.close()
