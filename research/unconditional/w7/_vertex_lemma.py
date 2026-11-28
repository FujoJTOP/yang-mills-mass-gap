import numpy as np
print("EST PEAK: 0.05 GB")
print("=== KEY LEMMA for the vertex reduction ===")
print("  claim: sum_mu sin^2(x_mu) >= sin^2( ||x|| )   for x in [-pi/2,pi/2]^4")
print("  (if true, then for fixed T=||x||^2 the minimal S is attained at a VERTEX)")
print()
rng=np.random.default_rng(11)
worst=1e9; arg=None
for _ in range(200):
    X=rng.uniform(-np.pi/2,np.pi/2,(50000,4))
    S=np.sum(np.sin(X)**2,axis=1); T=np.sum(X*X,axis=1)
    d=S-np.sin(np.sqrt(T))**2
    i=np.argmin(d)
    if d[i]<worst: worst=d[i]; arg=X[i]
print("  random 1e7 points : min of [S - sin^2(||x||)] = %.6e"%worst)
print("  at x =",arg)
if worst<0:
    print("  => the claim is FALSE (counterexample found)"); raise SystemExit
print("  => no violation in 1e7 random points")
print()
print("=== grid check (coarser, 4D) ===")
N=61
g=np.linspace(-np.pi/2,np.pi/2,N)
best=1e9; barg=None
for i in range(N):
    x0=g[i]
    for j in range(N):
        x1=g[j]
        x2=g
        S=np.sin(x0)**2+np.sin(x1)**2+np.sin(x2[None,:])**2+0  # placeholder
        # do it properly below
        break
    break
# vectorised over the full 4D grid in slabs
worst2=1e9; arg2=None
for i in range(N):
    x0=g[i]
    X1,X2,X3=np.meshgrid(g,g,g,indexing='ij')
    T=x0*x0+X1*X1+X2*X2+X3*X3
    S=np.sin(x0)**2+np.sin(X1)**2+np.sin(X2)**2+np.sin(X3)**2
    d=S-np.sin(np.sqrt(T))**2
    k=np.unravel_index(np.argmin(d),d.shape)
    if d[k]<worst2: worst2=d[k]; arg2=(x0,X1[k],X2[k],X3[k])
print("  grid %d^4 : min of [S - sin^2(||x||)] = %.6e  at %s"%(N,worst2,arg2))
print()
print("=== if the lemma holds, what follows ===")
print("  f = (T-S)/(4 S T) = (1/S - 1/T)/4")
print("  for fixed T, f is DECREASING in S (df/dS = -1/(4S^2) < 0)")
print("  => max over x with ||x||^2=T is attained when S is MINIMAL")
print("  => lemma says S >= sin^2(sqrt(T)), attained at a vertex x=(a,0,0,0) with a=sqrt(T)")
print("  => max_x f = max_a (1/sin^2 a - 1/a^2)/4  , a in (0,pi/2]")
print()
print("  and g(a)=1/sin^2 a - 1/a^2 :")
for a in (0.3,0.5,1.0,1.3,np.pi/2):
    print("     a=%.4f  g(a)=%.10f"%(a,1/np.sin(a)**2-1/a**2))
print("  => increasing; max at a=pi/2: %.12f  => f_max = %.12f"%(1/np.sin(np.pi/2)**2-1/(np.pi/2)**2,(1/np.sin(np.pi/2)**2-1/(np.pi/2)**2)/4))
print("  closed form 1/4 - 1/pi^2 = %.12f"%(0.25-1/np.pi**2))
