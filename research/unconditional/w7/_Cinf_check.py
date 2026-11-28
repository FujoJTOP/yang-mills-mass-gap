import numpy as np
print("EST PEAK: %.2f GB"%(3*41**4*8/1e9))
import time; t0=time.time()
print("=== independent verification of fork3 R37/R39 ===")
print()
print("[1] the one-variable inequality (sin a/a)^3 > cos a on (0, pi/2)")
a=np.linspace(1e-9,np.pi/2,400001)
d=(np.sin(a)/a)**3-np.cos(a)
print("   min over the grid = %.6e  at a=%.6f"%  (d.min(), a[d.argmin()]))
print("   (fork3 reports min = -3.33e-16, machine zero)")
print("   a^4 coefficient check: limit of ((sin a/a)^3-cos a)/a^4 = 1/40+1/12-1/24 = %.10f"%(1/40+1/12-1/24))
print("   numeric: %.10f"%(((np.sin(1e-4)/1e-4)**3-np.cos(1e-4))/1e-16))
print()
print("[2] independent max scan of f(x) = (T-S)/(4 S T), S=sum sin^2 x_mu, T=sum x_mu^2")
def f(x):
    S=np.sum(np.sin(x)**2,axis=-1); T=np.sum(x*x,axis=-1)
    with np.errstate(divide='ignore',invalid='ignore'):
        return (T-S)/(4*S*T)
# full 4D grid N=41
N=41
g=np.linspace(-np.pi/2,np.pi/2,N)
X=np.stack(np.meshgrid(g,g,g,g,indexing='ij'),axis=-1)
F=f(X); print("   grid %d^4 = %.2e points : max f = %.12f"%(N,N**4,np.nanmax(F)))
idx=np.unravel_index(np.nanargmax(F),F.shape)
print("   argmax = ",X[idx])
del X,F,g
# random
rng=np.random.default_rng(7)
best=-1;bx=None
for _ in range(40):
    if time.time()-t0>180: print("   TIME GUARD"); break
    Y=rng.uniform(-np.pi/2,np.pi/2,(200000,4))
    G=f(Y); i=np.argmax(G)
    if G[i]>best: best=G[i]; bx=Y[i]
print("   8e6 random points : max f = %.12f  at %s"%(best,bx))
print()
print("   closed form 1/4 - 1/pi^2 = %.12f"%(0.25-1/np.pi**2))
print("   ratio 1-4/pi^2 (single component) = %.12f"%(1-4/np.pi**2))
