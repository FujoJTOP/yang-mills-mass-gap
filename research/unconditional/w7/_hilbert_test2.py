import numpy as np
rng=np.random.default_rng(1)
print("EST PEAK: 0.02 GB")
print("=== positive-entry matrices: compare lam2/lam1 with tau and tanh(Delta/2), tanh(Delta/4) ===")
print("%-4s %-14s %-14s %-14s %-14s %-8s %-8s"%("n","lam2/lam1","tau","tanh(D/4)","tanh(D/2)","t>=r","th2>=r"))
nviol_t=0; nviol_th4=0; nviol_th2=0; tot=0
for trial in range(60):
    n=int(rng.integers(3,10))
    X=rng.standard_normal((n,n))*1.2
    A=np.exp(0.5*(X+X.T))
    A=np.maximum(A, 1e-12)
    w,V=np.linalg.eigh(A); o=np.argsort(w)[::-1]; w=w[o]; V=V[:,o]
    v=np.abs(V[:,0]); v/=np.sum(v)
    D=np.diag(v); B=np.linalg.solve(D,A@D)
    lam1=B[0].sum()  # row sums all = lam1
    P=B/lam1
    tau=0.5*max(np.abs(P[i]-P[j]).sum() for i in range(n) for j in range(n))
    Delta=max(np.log(B[i,j]*B[k,l]/(B[i,l]*B[k,j])) for i in range(n) for j in range(n) for k in range(n) for l in range(n))
    r=w[1]/w[0]; tot+=1
    if r>tau+1e-12: nviol_t+=1
    if r>np.tanh(Delta/4)+1e-12: nviol_th4+=1
    if r>np.tanh(Delta/2)+1e-12: nviol_th2+=1
    if trial<10:
        print("%-4d %-14.6f %-14.6f %-14.6f %-14.6f %-8s %-8s"%(n,r,tau,np.tanh(Delta/4),np.tanh(Delta/2),
              "OK" if r<=tau+1e-12 else "V", "OK" if r<=np.tanh(Delta/2)+1e-12 else "V"))
print()
print("  total %d trials"%tot)
print("  VIOLATIONS:  lam2<=tau : %d    lam2<=tanh(D/4) : %d    lam2<=tanh(D/2) : %d"%(nviol_t,nviol_th4,nviol_th2))
print()
print("=== check row sums are all equal (=lam1) ===")
n=6; X=rng.standard_normal((n,n))*1.0; A=np.exp(0.5*(X+X.T))
w,V=np.linalg.eigh(A); o=np.argsort(w)[::-1]; w=w[o]; V=V[:,o]
v=np.abs(V[:,0]); v/=np.sum(v); D=np.diag(v); B=np.linalg.solve(D,A@D)
print("  B row sums:",np.round(B.sum(axis=1),10),"  lam1=",w[0])
print("  Is B symmetric in any weighted sense? B_ij*? : check B vs B^T after D-similarity")
print("  ||B - B^T||_max =",np.abs(B-B.T).max())
