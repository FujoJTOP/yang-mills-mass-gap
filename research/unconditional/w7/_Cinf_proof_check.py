import numpy as np
print("EST PEAK: 0.05 GB")
print("=== FINAL independent check of PROOF-C-INFINITY-EXACT ===")
print()
# Lemma 1
print("[Lemma 1] u sin s >= sin(us) on (0,pi/u], u>=1")
bad=[]
for u in np.linspace(1,20,400):
    s=np.linspace(1e-9,np.pi/u,20001)
    d=u*np.sin(s)-np.sin(u*s)
    if d.min()<-1e-10: bad.append((u,d.min()))
print("   violations over 400 values of u:",len(bad))
# Lemma 2
print("[Lemma 2] k sin^2(r/sqrt k) >= sin^2 r, r in (0,pi], k=1..4")
for k in (1,2,3,4):
    r=np.linspace(1e-9,np.pi,400001)
    d=k*np.sin(r/np.sqrt(k))**2-np.sin(r)**2
    print("   k=%d min = %+.3e"%(k,d.min()))
# vertex lemma
print("[vertex lemma] S >= sin^2||x|| on the full box")
rng=np.random.default_rng(99); w=1e9
for _ in range(300):
    X=rng.uniform(-np.pi/2,np.pi/2,(50000,4))
    S=np.sum(np.sin(X)**2,axis=1); r=np.sqrt(np.sum(X*X,axis=1))
    w=min(w,(S-np.sin(r)**2).min())
print("   min over 1.5e7 random points = %+.3e"%w)
# g monotone
print("[g monotone] g(a)=1/sin^2 a - 1/a^2 increasing on (0,pi/2]")
a=np.linspace(1e-6,np.pi/2,400001)
g=1/np.sin(a)**2-1/a**2
print("   all diffs >=0 ? ", bool(np.all(np.diff(g)>=-1e-12)), "   g(pi/2)=%.12f"%(1-4/np.pi**2))
print()
print("[final] max f via grid 41^4")
g4=np.linspace(-np.pi/2,np.pi/2,41)
best=0
for i in range(41):
    X1,X2,X3=np.meshgrid(g4,g4,g4,indexing='ij')
    T=g4[i]**2+X1**2+X2**2+X3**2
    S=np.sin(g4[i])**2+np.sin(X1)**2+np.sin(X2)**2+np.sin(X3)**2
    with np.errstate(divide='ignore',invalid='ignore'):
        F=(T-S)/(4*S*T)
    m=np.nanmax(F)
    if m>best: best=m
print("   max f = %.15f"%best)
print("   1/4-1/pi^2 = %.15f"%(0.25-1/np.pi**2))
print("   equal? %s"%(abs(best-(0.25-1/np.pi**2))<1e-14))
