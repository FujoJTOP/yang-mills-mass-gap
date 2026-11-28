import numpy as np
print("EST PEAK: 0.01 GB")
rng=np.random.default_rng(3)
n=5
X=rng.standard_normal((n,n))*1.2
A=np.exp(0.5*(X+X.T)); A=np.maximum(A,1e-14)
w,V=np.linalg.eigh(A); o=np.argsort(w)[::-1]; w=w[o]; V=V[:,o]
v=np.abs(V[:,0]); v/=v.sum()
Vm=np.diag(v)
B=np.linalg.solve(Vm, A@Vm)
print("B row sums:",np.round(B.sum(axis=1),12),"  lam1=",w[0])
lam1=w[0]
P=B/lam1
print("P row sums:",np.round(P.sum(axis=1),12))
print("P@1 =",np.round(P@np.ones(n),12))
# eigenvalues of P (non-symmetric)
evP=np.linalg.eigvals(P); evP=np.sort(np.real(evP))[::-1]
print("eig(P) =",np.round(evP,12))
print("lam(A)/lam1 =",np.round(w/lam1,12))
# Dirichlet form check on f = second eigenvector of A
f=V[:,1]
E=f@Vm@(np.eye(n)-P)@f
Var=f@Vm@f-(v@f)**2
print()
print("f = second eigenvector of A")
print("  E(f,f)          =",E)
print("  Var_v(f)        =",Var)
print("  E/Var           =",E/Var)
print("  1-lam2/lam1     =",1-w[1]/w[0])
print()
# also check with f = second eigenvector of P (right)
evR,VR=np.linalg.eig(P); oo=np.argsort(np.real(evR))[::-1]; evR=np.real(evR)[oo]; VR=VR[:,oo]
print("  right eigenvectors of P: top evals",np.round(evR[:3],12))
# check reversibility: Vm P vs P^T Vm
print("  ||Vm P - P^T Vm||_max =",np.abs(Vm@P-P.T@Vm).max())
