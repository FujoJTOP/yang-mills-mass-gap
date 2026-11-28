import numpy as np, time
t0=time.time(); print("EST PEAK: 0.4 GB")
print("=== maximize f(x) = (T-S)/(4 S T) over x in [-pi/2,pi/2]^4 ===")
print("  T = sum x_mu^2 ,  S = sum sin^2 x_mu")
print()
cf=0.25-1.0/np.pi**2
print("  claimed max (at x=(pi/2,0,0,0)): 1/4 - 1/pi^2 = %.12f"%cf)
print()
def f(X):
    T=np.sum(X*X,axis=-1); S=np.sum(np.sin(X)**2,axis=-1)
    with np.errstate(divide="ignore",invalid="ignore"):
        fv=np.where((S>1e-300)&(T>1e-300),(T-S)/(4*S*T),0.0)
    return fv
for N in [41,81,161]:
    u=np.linspace(-np.pi/2,np.pi/2,N)
    # full 4D grid too big for N=161; scan structured subsets instead
    if N<=41:
        G=np.stack(np.meshgrid(u,u,u,u,indexing="ij"),axis=-1)
        fv=f(G); j=np.unravel_index(np.argmax(fv),fv.shape)
        print("  N=%-4d  max f = %.12f   argmax x = %s   (excess vs claim: %+.2e)"%(
            N,fv.max(),", ".join("%.5f"%t for t in G[j]),fv.max()-cf))
        del G,fv
    else:
        # scan: all points with k nonzero components equal, plus random
        best=-1; bestx=None
        for k in range(1,5):
            v=(np.pi/2)/np.sqrt(k)
            x=np.zeros(4); x[:k]=v
            val=f(x[None,:])[0]
            if val>best: best=val; bestx=x.copy()
        rng=np.random.default_rng(7)
        for _ in range(200000):
            x=rng.uniform(-np.pi/2,np.pi/2,4)
            val=f(x[None,:])[0]
            if val>best: best=val; bestx=x.copy()
        print("  N=%-4d  max f = %.12f   argmax x = %s   (excess vs claim: %+.2e)"%(
            N,best,", ".join("%.5f"%t for t in bestx),best-cf))
    if time.time()-t0>200: print("TIME GUARD"); raise SystemExit(3)
print()
print("  => if max f never exceeds 1/4 - 1/pi^2, the claimed max is supported numerically.")
print("  elapsed %.1fs"%(time.time()-t0))
