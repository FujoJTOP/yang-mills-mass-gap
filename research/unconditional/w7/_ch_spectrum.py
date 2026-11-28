import numpy as np
print("EST PEAK: 0.05 GB")
# transverse displacements: 4 links x 2 components (perp to n) = 8 dims
# c_h = (1/8) sum_{mu<nu} |t_mu d_nu - t_nu d_mu|^2   (d_mu in R^2)
def ch_matrix(t):
    # build the 8x8 quadratic form Q(d) = (1/8) sum |t_mu d_nu - t_nu d_mu|^2
    A=np.zeros((8,8))
    for mu in range(4):
        for nu in range(4):
            if nu==mu: continue
            # |t_mu d_nu - t_nu d_mu|^2 contributes (1/8) but each pair counted once in the sum -> use 1/16 for ordered
            c=1.0/16.0
            # term t_mu^2 |d_nu|^2
            for k in range(2): A[2*nu+k,2*nu+k]+=c*t[mu]**2
            # term t_nu^2 |d_mu|^2
            for k in range(2): A[2*mu+k,2*mu+k]+=c*t[nu]**2
            # cross -2 t_mu t_nu d_nu . d_mu
            for k in range(2): A[2*nu+k,2*mu+k]+= -c*t[mu]*t[nu]
    return 0.5*(A+A.T)
print("=== check the matrix reproduces c_h on a random d ===")
rng=np.random.default_rng(1)
t=np.array([0.5,0.5,0.5,0.5]); t/=np.linalg.norm(t)
A=ch_matrix(t)
d=rng.normal(size=(4,2))
s=0.0
for mu in range(4):
    for nu in range(mu+1,4):
        v=t[mu]*d[nu]-t[nu]*d[mu]; s+=v@v
print("  direct c_h = %.12f   d^T A d = %.12f   diff %.2e"%(s/8, d.reshape(-1)@A@d.reshape(-1), abs(s/8-d.reshape(-1)@A@d.reshape(-1))))
print()
print("=== gauge zero modes: d_mu = t_mu w  (w in R^2) ===")
for w in (np.array([1.,0]),np.array([0.,1.]),np.array([0.6,0.8])):
    d=np.outer(t,w)
    print("  w=%s : c_h = %.3e"%(np.round(w,2), d.reshape(-1)@A@d.reshape(-1)))
print()
print("=== spectrum of c_h on the space orthogonal to the gauge directions ===")
G=[]
for w in (np.array([1.,0]),np.array([0.,1.])):
    G.append(np.outer(t,w).reshape(-1))
G=np.array(G).T                      # 8x2
# orthonormalize
Qq,_=np.linalg.qr(G)
P=np.eye(8)-Qq@Qq.T
# restricted operator
ev=np.linalg.eigvalsh(P@A@P)
ev=np.sort(ev)
print("  eigenvalues (8):",np.round(ev,10))
nz=ev[ev>1e-10]
print("  nonzero (physical) eigenvalues:",np.round(nz,10))
print("  min nonzero = %.10f"%nz[0] if len(nz) else "  none")
print()
print("=== minimize over t (uniform t vs non-uniform) ===")
best=(1e9,None)
for s_ in range(8):
    r=np.random.default_rng(s_).normal(size=4); tt=np.abs(r); tt/=np.linalg.norm(tt)
    A2=ch_matrix(tt)
    G2=np.array([np.outer(tt,np.array([1.,0])).reshape(-1),np.outer(tt,np.array([0.,1])).reshape(-1)]).T
    Qq2,_=np.linalg.qr(G2); P2=np.eye(8)-Qq2@Qq2.T
    ev2=np.sort(np.linalg.eigvalsh(P2@A2@P2)); nz2=ev2[ev2>1e-10]
    print("  t=%s : min nonzero c_h = %.10f"%(np.round(tt,4),nz2[0] if len(nz2) else -1))
    if len(nz2) and nz2[0]<best[0]: best=(nz2[0],tt)
print()
print("  BEST: min c_h = %.10f  at t=%s"%(best[0],np.round(best[1],4)))
