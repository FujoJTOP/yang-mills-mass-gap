import time, mpmath as mp
mp.mp.dps=80
t0=time.time()
for beta in (100,200):
    nm=int(1.5*beta)+60
    t=time.time()
    v=[mp.besseli(n,beta) for n in range(nm+2)]
    print("beta",beta,"nmax",nm,"time %.2fs"%(time.time()-t),"last",mp.nstr(v[-1],3))
print("total %.1f"%(time.time()-t0))
