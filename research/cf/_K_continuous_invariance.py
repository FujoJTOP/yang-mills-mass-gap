import numpy as np, io, sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_K_continuous_invariance.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): continuous SU(2), d_s=2, L=1 -> NL_space=2, plaq=1, tp=2 => 2+1D (NOT 4D)")
P("EST PEAK: ~0.5 GB")
rng=np.random.default_rng(2024)
def rand_su2(n):
    th=rng.uniform(0,np.pi,int(2.5*n))
    th=th[np.sin(th)**2>rng.uniform(0,1,len(th))][:n]
    k=len(th); ph=2*np.pi*rng.random(k); ct=2*rng.random(k)-1; st=np.sqrt(1-ct**2)
    return np.stack([np.cos(th),np.sin(th)*st*np.cos(ph),np.sin(th)*st*np.sin(ph),np.sin(th)*ct],axis=1)
def qmul(p,r):
    # p,r shape (...,4)
    s=p[...,0]*r[...,0]-np.sum(p[...,1:]*r[...,1:],axis=-1)
    v=p[...,0:1]*r[...,1:]+r[...,0:1]*p[...,1:]+np.cross(p[...,1:],r[...,1:])
    return np.concatenate([s[...,None],v],axis=-1)
def qconj(q): return np.concatenate([q[...,0:1],-q[...,1:]],axis=-1)
def retr(q): return 2*q[...,0]
def Kval(U0,U1,V0,V1,beta,nw=300000):
    w=rand_su2(nw)
    wi=qconj(w)
    D0=qmul(qmul(qmul(w,U0),wi),qconj(V0))
    D1=qmul(qmul(qmul(w,U1),wi),qconj(V1))
    e=np.exp(beta*(retr(D0)+retr(D1)))
    return float(e.mean()), float(e.std()/np.sqrt(nw))
beta=1.0
P("")
P("=== test 1: gauge invariance  K[hU h^-1, hV h^-1] = K[U,V] ===")
P("%-6s %-18s %-18s %-12s"%("sample","K[U,V]","K[hUh^-1,hVh^-1]","rel diff"))
for t in range(4):
    U0,U1,V0,V1=[rand_su2(1)[0] for _ in range(4)]
    h=rand_su2(1)[0]; hi=qconj(h)
    k1,e1=Kval(U0,U1,V0,V1,beta)
    k2,_=Kval(qmul(qmul(h,U0),hi),qmul(qmul(h,U1),hi),qmul(qmul(h,V0),hi),qmul(qmul(h,V1),hi),beta)
    P("%-6d %-18.10f %-18.10f %-12.2e"%(t,k1,k2,abs(k1-k2)/k1))
P("")
P("=== test 2: symmetry  K[U,V] = K[V,U]  (reflection positivity) ===")
for t in range(3):
    U0,U1,V0,V1=[rand_su2(1)[0] for _ in range(4)]
    k1,_=Kval(U0,U1,V0,V1,beta)
    k2,_=Kval(V0,V1,U0,U1,beta)
    P("   sample %d : K[U,V]=%.10f  K[V,U]=%.10f  rel=%.2e"%(t,k1,k2,abs(k1-k2)/k1))
P("")
P("=== test 3: diagonals and reference points (beta=1) ===")
one=np.array([1.0,0,0,0])
for name,(U0,U1,V0,V1) in [("U=V=1",(one,one,one,one)),
                            ("V=1, U=1",(one,one,one,one))]:
    k,s=Kval(U0,U1,V0,V1,beta)
    P("   %-10s K=%.10f +- %.2e   [Phi(1)=e^{beta*4}]"%(name,k,s))
P("   e^{4 beta} = %.10f"%np.exp(4*beta))
P("")
P("=== reading ===")
P("  gauge invariance and symmetry are the two properties that justify the orbit-pair reduction (CF202/CF205).")
OUT.close()

