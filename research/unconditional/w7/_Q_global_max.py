import numpy as np
print("EST PEAK: 0.05 GB")
def Qf(th):
    s=0.0
    for mu in range(4):
        for nu in range(mu+1,4):
            c=np.cross(th[mu],th[nu]); s+=c@c
    return s/8.0
def dQ(th):
    g=np.zeros_like(th)
    for mu in range(4):
        for nu in range(4):
            if nu==mu: continue
            g[mu]+=(th[nu]@th[nu])*th[mu]-(th[mu]@th[nu])*th[nu]
    return g/4.0
def ascend(v,iters=6000,step=0.02):
    v=v/np.linalg.norm(v)
    for _ in range(iters):
        v=v+step*dQ(v.reshape(4,3)).reshape(12); v/=np.linalg.norm(v)
    return Qf(v.reshape(4,3)),v
best=(-1,None)
rng=np.random.default_rng(0)
# include the tetrahedron and the "3+1" as starting points
seeds=[np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]],dtype=float).reshape(12),
       np.array([[1,0,0],[0,1,0],[0,0,1],[1,0,0]],dtype=float).reshape(12)]
seeds+= [rng.normal(size=12) for _ in range(200)]
for s in seeds:
    val,v=ascend(s)
    if val>best[0]: best=(val,v)
print("=== global max of Q on \\|th\\|=1 (200+2 starts, analytic gradient) ===")
print("  max Q      = %.12f"%best[0])
print("  1/24       = %.12f"%  (1/24))
print("  3/64       = %.12f"%  (3/64))
print("  diff max-1/24 = %.3e"%(best[0]-1/24))
print()
print("=== the maximizer's link norms \\|th_mu\\| ===")
print("  ",np.round([np.linalg.norm(best[1].reshape(4,3)[i]) for i in range(4)],8))
print("=== pairwise cosines (a_mu . a_nu)/(|a_mu||a_nu|) ===")
A=best[1].reshape(4,3); nrm=np.linalg.norm(A,axis=1)
C=(A@A.T)/np.outer(nrm,nrm)
print(np.round(C,6))
