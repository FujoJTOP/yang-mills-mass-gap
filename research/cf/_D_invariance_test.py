import numpy as np, io, sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_D_invariance_test.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): continuous SU(2), d_s=2, L=1 -> NL=2, plaq=1, tp=2 => 2+1D (NOT 4D)")
P("EST PEAK: ~0.5 GB")
P("")
P("  DECISIVE TEST: is K[D U, V] = K[U, V] ?")
P("  D is the centre map U_l -> -U_l, which IS a gauge transformation (g_x = +-1).")
P("  If K is gauge invariant, then K[DU,V]=K[U,V], hence T[DU,V]=T[U,V]")
P("  and therefore T_eps = (1/2)(T - DT) = 0, i.e. mu_eps = 0 and the sector criterion is VACUOUS.")
rng=np.random.default_rng(737)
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
NW=20000
w=rand_su2(NW)
def Kval(U0,U1,V0,V1,beta):
    acc=np.zeros(NW)
    for (X,Y) in ((U0,V0),(U1,V1)):
        A=qm(qm(w,X[None,:]),qc(w))
        acc+=retr(qm(A,qc(Y)[None,:]))
    e=np.exp(beta*acc)
    return float(e.mean()), float(e.std()/np.sqrt(NW))
beta=1.0
P("")
P("%-6s %-18s %-18s %-14s %-14s"%("trial","K[U,V]","K[DU,V]","diff","MC sigma"))
for t in range(4):
    U0,U1,V0,V1=[rand_su2(1)[0] for _ in range(4)]
    k1,s1=Kval(U0,U1,V0,V1,beta)
    k2,s2=Kval(-U0,-U1,V0,V1,beta)
    P("%-6d %-18.10f %-18.10f %-14.2e %-14.2e"%(t,k1,k2,abs(k1-k2),max(s1,s2)))
P("")
P("  ALSO test invariance in the second argument: K[U, D V]")
for t in range(2):
    U0,U1,V0,V1=[rand_su2(1)[0] for _ in range(4)]
    k1,_=Kval(U0,U1,V0,V1,beta); k3,_=Kval(U0,U1,-V0,-V1,beta)
    P("   K[U,V]=%.10f  K[U,DV]=%.10f  diff=%.2e"%(k1,k3,abs(k1-k3)))
P("")
P("  => if diffs are at MC noise level, K is D-invariant in each argument and T_eps = 0.")
OUT.close()
