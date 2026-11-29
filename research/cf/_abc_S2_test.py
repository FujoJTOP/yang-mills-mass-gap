import numpy as np, io, sys, time
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_abc_S2_test.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
t0=time.time()
P("dimcheck (CLAUDE.md 7.7): continuous SU(2), d_s=2, L=1 -> NL=2, plaq=1, tp=2 => 2+1D (NOT 4D)")
P("  (a,b,c) grid (CF204): the link swap U_0<->U_1 is the EXACT index permutation (a,b)<->(b,a).")
P("EST PEAK: ~0.8 GB")
rng=np.random.default_rng(838)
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
n=6; nc=3
edges=np.linspace(-2,2,n+1); av=(edges[:-1]+edges[1:])/2; da=4.0/n
assert np.allclose(av+av[::-1],0.0), "grid must be symmetric in a"
pts=[]; idx={}; wts=[]
for ia in range(n):
    for ib in range(n):
        a=av[ia]; b=av[ib]
        rad=np.sqrt(max((4-a*a)*(4-b*b),0))/2.0
        wc=2*rad/nc
        for ic in range(nc):
            c=a*b/2.0+rad*(2*(ic+0.5)/nc-1)
            idx[(ia,ib,ic)]=len(pts)
            pts.append((a,b,c)); wts.append(da*da*wc)
pts=np.array(pts); wts=np.array(wts)*(1/(4*np.pi**2)); wts=wts/wts.sum()
NP=len(pts); P("  grid %d points (n=%d, nc=%d) ; sum w = %.10f"%(NP,n,nc,wts.sum()))
def rep(a,b,c):
    th0=np.arccos(np.clip(a/2,-1,1)); th1=np.arccos(np.clip(b/2,-1,1))
    s0=np.sin(th0); s1=np.sin(th1); den=s0*s1
    psi=0.0 if den<1e-9 else np.arccos(np.clip((np.cos(th0)*np.cos(th1)-c/2.0)/den,-1,1))
    return (np.array([np.cos(th0),0,0,s0]), np.array([np.cos(th1),s1*np.sin(psi),0,s1*np.cos(psi)]))
U0=np.array([rep(*p)[0] for p in pts]); U1=np.array([rep(*p)[1] for p in pts])
V0c=qc(U0); V1c=qc(U1)
a=2*U0[:,0]; b=2*U1[:,0]; c=retr(qm(U0,U1))
P("  consistency: grid c vs computed c : max|diff| = %.2e"%np.max(np.abs(pts[:,2]-c)))
def rc(a,b,c):
    a0=a/2.0; b0=b/2.0; A=1-a*a/4.0; B=1-b*b/4.0; x=a0*b0-c/2.0
    return 2.0*(c*c/4.0+2*a0*b0*x+a0*a0*B+b0*b0*A-A*B+x*x)
com=rc(a,b,c)
# swap permutation (ia,ib,ic) -> (ib,ia,ic)
perm=np.array([idx[(ib,ia,ic)] for (ia,ib,ic) in [(x,y,z) for x in range(n) for y in range(n) for z in range(nc)]])
Pm=np.zeros((NP,NP)); Pm[np.arange(NP),perm]=1.0
# verify: U0[perm] should equal U1
P("  check: max|U0[perm]-U1| = %.2e   (should be 0)"%np.max(np.abs(U0[perm]-U1)))
P("         max|U1[perm]-U0| = %.2e"%np.max(np.abs(U1[perm]-U0)))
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
    ev,V=np.linalg.eig(A); o=np.argsort(ev.real)[::-1]; ev=ev.real[o]; V=V[:,o].real
    P("")
    P("=== beta=%.2f ===   top 5: %s"%(beta,np.array2string(ev[:5],precision=6)))
    P("   ||[A,Pm]||/||A|| = %.3e  (0 => S_2 is an exact symmetry)"%(np.linalg.norm(A@Pm-Pm@A)/np.linalg.norm(A)))
    for lo,hi in [(0,1),(1,3)]:
        sub=V[:,lo:hi]
        G=sub.T@(wts[:,None]*sub); Gi=np.linalg.pinv(G)
        Rm=Gi@(sub.T@(wts[:,None]*(Pm@sub)))
        e=np.linalg.eigvals(Rm)
        P("   cluster %d..%d : swap eigenvalues %s ; trace=%.6f"%(lo,hi-1,np.array2string(e,precision=5),np.trace(Rm)))
P("")
P("  total %.0fs"%(time.time()-t0))
OUT.close()
