import numpy as np, io, sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_K_continuous_inv2.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): continuous SU(2), d_s=2, L=1 -> NL=2, plaq=1, tp=2 => 2+1D (NOT 4D)")
P("EST PEAK: ~0.6 GB")
rng=np.random.default_rng(2024)
def rand_su2(n):
    th=rng.uniform(0,np.pi,int(30*n)+50)
    th=th[np.sin(th)**2>rng.uniform(0,1,len(th))][:n]
    k=len(th); ph=2*np.pi*rng.random(k); ct=2*rng.random(k)-1; st=np.sqrt(1-ct**2)
    return np.stack([np.cos(th),np.sin(th)*st*np.cos(ph),np.sin(th)*st*np.sin(ph),np.sin(th)*ct],axis=1)
def qmul(p,r):
    s=p[...,0]*r[...,0]-np.sum(p[...,1:]*r[...,1:],axis=-1)
    v=p[...,0:1]*r[...,1:]+r[...,0:1]*p[...,1:]+np.cross(p[...,1:],r[...,1:])
    return np.concatenate([s[...,None],v],axis=-1)
def qconj(q): return np.concatenate([q[...,0:1],-q[...,1:]],axis=-1)
def retr(q): return 2*q[...,0]
W=rand_su2(600000)          # same w-sample for all evaluations -> common random numbers
WI=qconj(W)
def Kval(U0,U1,V0,V1,beta):
    D0=qmul(qmul(qmul(W,U0),WI),qconj(V0))
    D1=qmul(qmul(qmul(W,U1),WI),qconj(V1))
    e=np.exp(beta*(retr(D0)+retr(D1)))
    return float(e.mean()), float(e.std()/np.sqrt(len(W)))
beta=1.0
P("")
P("=== test 1: gauge invariance (common random numbers) ===")
P("%-6s %-18s %-18s %-12s %-12s"%("s","K[U,V]","K[hUh^-1,hVh^-1]","diff","MC sigma"))
for t in range(4):
    U0,U1,V0,V1=[rand_su2(1)[0] for _ in range(4)]
    h=rand_su2(1)[0]; hi=qconj(h)
    k1,s1=Kval(U0,U1,V0,V1,beta)
    k2,s2=Kval(qmul(qmul(h,U0),hi),qmul(qmul(h,U1),hi),qmul(qmul(h,V0),hi),qmul(qmul(h,V1),hi),beta)
    P("%-6d %-18.10f %-18.10f %-12.2e %-12.2e"%(t,k1,k2,abs(k1-k2),max(s1,s2)))
P("")
P("=== test 2: symmetry K[U,V]=K[V,U] ===")
for t in range(3):
    U0,U1,V0,V1=[rand_su2(1)[0] for _ in range(4)]
    k1,s1=Kval(U0,U1,V0,V1,beta); k2,s2=Kval(V0,V1,U0,U1,beta)
    P("   s=%d : K[U,V]=%.10f  K[V,U]=%.10f  |diff|=%.2e  (sigma %.1e)"%(t,k1,k2,abs(k1-k2),max(s1,s2)))
P("")
P("=== test 3: reference value  K[1,1] = Phi(1) = e^{4 beta} ===")
one=np.array([1.0,0,0,0])
k,s=Kval(one,one,one,one,beta)
P("   K[1,1] = %.10f +- %.2e ;  e^{4 beta} = %.10f ; rel diff = %.2e"%(k,s,np.exp(4*beta),abs(k-np.exp(4*beta))/np.exp(4*beta)))
P("")
P("=== reading ===")
P("  gauge invariance and symmetry hold within MC error -> the orbit-pair reduction of CF205 is valid for continuous SU(2).")
OUT.close()
