import numpy as np
from scipy.linalg import eigh
print("EST PEAK: 0.01 GB")
print("=== CORRECTED Poincare identity: 1-lam2/lam1 == inf_{v^T f=0} E(f,f)/Var_v(f) ===")
rng=np.random.default_rng(11)
bad=0; tot=0
for trial in range(40):
    n=int(rng.integers(3,9))
    X=rng.standard_normal((n,n))*1.2
    A=np.exp(0.5*(X+X.T)); A=np.maximum(A,1e-14)
    w,V=np.linalg.eigh(A); o=np.argsort(w)[::-1]; w=w[o]; V=V[:,o]
    v=np.abs(V[:,0]); v/=v.sum()
    Vm=np.diag(v)
    B=np.linalg.solve(Vm, A@Vm); lam1=B[0].sum()
    P=B/lam1
    P=0.5*(P+ (Vm@P.T@np.linalg.inv(Vm)))  # enforce symmetry in v-metric (should already hold)
    L=Vm@(np.eye(n)-P); L=0.5*(L+L.T)
    K=Vm-np.outer(v,v)
    # v-orthogonal complement of constant: {f : v^T f = 0}
    proj=np.eye(n)-np.outer(np.ones(n),v)     # (I - 1 v^T): kills v^T f
    bas=np.linalg.svd(proj)[0][:,:n-1]         # Euclidean-orthonormal basis of range(proj)
    # verify: v^T bas ~ 0
    ortho_check=np.abs(v@bas).max()
    Lp=bas.T@L@bas; Kp=bas.T@K@bas
    mu=eigh(Lp,Kp)[0]
    gap_poincare=mu.min()
    r=w[1]/w[0]
    err=abs(gap_poincare-(1-r))
    tot+=1
    if err>1e-9: bad+=1
    if trial<6:
        print("  n=%-2d  1-lam2/lam1=%.12f  Gap_Poincare=%.12f  diff=%.2e  (v^T bas max=%.1e)"%(n,1-r,gap_poincare,err,ortho_check))
print()
print("  total %d, mismatches(>1e-9): %d"%(tot,bad))
