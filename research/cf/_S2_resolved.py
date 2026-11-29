import numpy as np, io, sys, time
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_S2_resolved.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
t0=time.time()
P("dimcheck (CLAUDE.md 7.7): continuous SU(2), d_s=2, L=1 -> NL=2, plaq=1, tp=2 => 2+1D (NOT 4D)")
P("  Is K exactly S_2-symmetric (link swap)?  If so lambda_1,lambda_2 are EXACTLY degenerate.")
P("  Split the spectrum into P-even and P-odd sectors.")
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
NP=len(pts)
# P: swap theta_0 <-> theta_1 (psi unchanged)
key={}
for i,p in enumerate(pts): key[(round(p[0],12),round(p[1],12),round(p[2],12))]=i
perm=np.zeros(NP,dtype=int)
for i,p in enumerate(pts):
    perm[i]=key[(round(p[1],12),round(p[0],12),round(p[2],12))]
P("  P is an involution: ",bool(np.all(perm[perm]==np.arange(NP))))
U0=np.array([[np.cos(p[0]),0,0,np.sin(p[0])] for p in pts])
U1=np.array([[np.cos(p[1]),np.sin(p[1])*np.sin(p[2]),0,np.sin(p[1])*np.cos(p[2])] for p in pts])
V0c=qc(U0); V1c=qc(U1)
NW=200
W=rand_su2(NW); WI=qc(W)
B0=np.array([qm(qm(W,U0[i]),WI) for i in range(NP)])
B1=np.array([qm(qm(W,U1[i]),WI) for i in range(NP)])
for beta in (1.0,2.0):
    K=np.zeros((NP,NP))
    for i in range(NP):
        D0=qm(B0[i][:,None,:],V0c[None,:,:]); D1=qm(B1[i][:,None,:],V1c[None,:,:])
        K[i,:]=np.mean(np.exp(beta*(retr(D0)+retr(D1))),axis=0)
    K=0.5*(K+K.T)
    # S_2 symmetry test
    asym=np.max(np.abs(K-K[np.ix_(perm,perm)]))/np.max(np.abs(K))
    P("")
    P("=== beta=%.2f : S_2 symmetry of K: max|K - PKP|/max|K| = %.6e"%(beta,asym))
    As=sw=None
    sw=np.sqrt(wts)
    A2=sw[:,None]*K*sw[None,:]; A2=0.5*(A2+A2.T)
    ev=np.linalg.eigvalsh(A2)[::-1]
    P("   full spectrum top6/lambda0: "+" ".join("%.6e"%(x/ev[0]) for x in ev[:6]))
    # symmetrize and split into even/odd
    Ps=np.zeros((NP,NP)); Ps[np.arange(NP),perm]=1.0
    Ke=0.5*(K+K[np.ix_(perm,perm)]); Ko=0.5*(K-K[np.ix_(perm,perm)])
    Ae=sw[:,None]*Ke*sw[None,:]; Ae=0.5*(Ae+Ae.T)
    Ao=sw[:,None]*Ko*sw[None,:]; Ao=0.5*(Ao+Ao.T)
    ee=np.linalg.eigvalsh(Ae)[::-1]; eo=np.linalg.eigvalsh(Ao)[::-1]
    P("   EVEN sector top5/lambda0_max: "+" ".join("%.6e"%(x/ee[0]) for x in ee[:5]))
    P("   ODD  sector top5/lambda0_max: "+" ".join("%.6e"%(x/eo[0]) for x in eo[:5]))
    P("   even max = %.6e ; odd max = %.6e ; ratio = %.6f"%(ee[0],eo[0],eo[0]/ee[0]))
P("")
P("  total %.0fs"%(time.time()-t0))
OUT.close()
