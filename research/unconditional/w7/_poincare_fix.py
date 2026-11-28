import numpy as np
from scipy.linalg import eigh
print("EST PEAK: 0.01 GB")
rng=np.random.default_rng(5)
print("=== CORRECT reversibility weight pi = v^2 ===")
n=5; X=rng.standard_normal((n,n))*1.2
A=np.exp(0.5*(X+X.T)); A=np.maximum(A,1e-14)
w,V=np.linalg.eigh(A); o=np.argsort(w)[::-1]; w=w[o]; V=V[:,o]
v=np.abs(V[:,0]); v/=v.sum()
Vm=np.diag(v)
B=np.linalg.solve(Vm,A@Vm); lam1=w[0]; P=B/lam1
Pi=np.diag(v**2); pi=v**2/np.sum(v**2)
print("  ||Pi P - P^T Pi||_max =",np.abs(Pi@P-P.T@Pi).max())
print("  pi P = pi ?",np.abs(pi@P-pi).max())
print("  pi = v^2 normalized? ", np.allclose(pi, v**2/np.sum(v**2)))
print()
print("=== Poincare identity with pi = v^2 : 1-lam2/lam1 == inf E/Var_pi ? ===")
bad=0; tot=0
for trial in range(40):
    n=int(rng.integers(3,9))
    X=rng.standard_normal((n,n))*1.2
    A=np.exp(0.5*(X+X.T)); A=np.maximum(A,1e-14)
    w,V=np.linalg.eigh(A); o=np.argsort(w)[::-1]; w=w[o]; V=V[:,o]
    v=np.abs(V[:,0]); v/=v.sum()
    Vm=np.diag(v); B=np.linalg.solve(Vm,A@Vm); lam1=w[0]; P=B/lam1
    pi=v**2; pi=pi/pi.sum(); Pi=np.diag(pi)
    # Dirichlet form in l^2(pi): L = Pi(I-P), symmetric by reversibility
    L=Pi@(np.eye(n)-P); L=0.5*(L+L.T)
    K=Pi-np.outer(pi,pi)
    proj=np.eye(n)-np.outer(np.ones(n),pi)
    bas=np.linalg.svd(proj)[0][:,:n-1]
    gc=eigh(bas.T@L@bas, bas.T@K@bas)[0].min()
    r=w[1]/w[0]; err=abs(gc-(1-r)); tot+=1
    if err>1e-9: bad+=1
    if trial<5: print("  n=%-2d  1-lam2/lam1=%.12f  Gap_Poincare(pi=v^2)=%.12f  diff=%.2e"%(n,1-r,gc,err))
print("  total %d, mismatches: %d"%(tot,bad))
