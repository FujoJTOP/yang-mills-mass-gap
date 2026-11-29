import numpy as np, io, sys
sys.stdout=io.TextIOWrapper(sys.stdout.buffer,encoding='utf-8',errors='replace')
OUT=open("research/cf/_cinf_check.out","w",encoding="utf-8")
def P(*a):
    s=" ".join(str(x) for x in a); OUT.write(s+"\n"); OUT.flush(); print(s)
P("dimcheck (CLAUDE.md 7.7): this is a MOMENTUM-space computation, d=4 (BZ = [-pi/2,pi/2]^4)")
P("  no lattice links / plaquettes are exponentiated here -> the 4 lattice quantities are N/A")
P("  d = 4 (spacetime), BZ dimension = 4  <-- the dimension that matters")
P("")
P("f(x) = (1/4)(1/S - 1/T),  S = sum_mu sin^2 x_mu,  T = sum_mu x_mu^2")
P("claimed  C_inf = 1/4 - 1/pi^2 = %.12f" % (0.25 - 1.0/np.pi**2))
P("")
# analytic candidates: k components at +-pi/2, rest 0
P("--- analytic candidates: k components at +-pi/2, 4-k at 0 ---")
for k in range(1,5):
    S=k*1.0; T=k*(np.pi/2)**2
    f=0.25*(1.0/S-1.0/T)
    P("  k=%d : S=%.6f T=%.6f  f=%.12f   (1/(4k))(1-4/pi^2)=%.12f"%(k,S,T,f,(1.0/(4*k))*(1-4/np.pi**2)))
P("")
# brute-force grid + local refine
def f(x):
    S=np.sum(np.sin(x)**2); T=np.sum(x**2)
    if S<=0 or T<=0: return 0.0
    return 0.25*(1.0/S-1.0/T)
best=(-1e9,None)
for n in (11,21,41):
    g=np.linspace(-np.pi/2,np.pi/2,n)
    # separable into 4 dims: use itertools over 4 indices (n^4 manageable for n<=41? 41^4=2.8e6 ok)
    import itertools
    G=np.meshgrid(g,g,g,g,indexing='ij')
    X=np.stack([G[i].ravel() for i in range(4)],axis=1)
    S=(np.sin(X)**2).sum(axis=1); T=(X**2).sum(axis=1)
    with np.errstate(divide='ignore',invalid='ignore'):
        F=0.25*(1.0/S-1.0/T)
    F=np.nan_to_num(F,nan=0.0)
    i=int(np.argmax(F))
    P("  grid n=%2d : max f = %.12f  at x = %s"%(n,F[i],np.round(X[i],6)))
    if F[i]>best[0]: best=(F[i],X[i].copy())
    del G,X,S,T,F
P("")
# local refinement from the analytic point (pi/2,0,0,0)
from scipy.optimize import minimize
x0=np.array([np.pi/2-1e-6,1e-6,1e-6,1e-6])
res=minimize(lambda x:-f(x),x0,method='Nelder-Mead',options={'xatol':1e-12,'fatol':1e-15,'maxiter':20000})
P("  local refine from (pi/2,0,0,0): -f = %.12f  at x = %s"%(res.fun,np.round(res.x,8)))
x0b=np.array([np.pi/2-1e-6,np.pi/2-1e-6,1e-6,1e-6])
res2=minimize(lambda x:-f(x),x0b,method='Nelder-Mead',options={'xatol':1e-12,'fatol':1e-15,'maxiter':20000})
P("  local refine from (pi/2,pi/2,0,0): -f = %.12f  at x = %s"%(res2.fun,np.round(res2.x,8)))
target=0.25-1.0/np.pi**2
P("")
P("=== VERDICT ===")
P("  brute-force grid (n=41) max : %.12f"%best[0])
P("  claimed C_inf              : %.12f"%target)
P("  difference                 : %.3e"%(best[0]-target))
P("  => C_inf = 1/4 - 1/pi^2 CONFIRMED" if abs(best[0]-target)<1e-9 else "  => MISMATCH")
OUT.close()
