import numpy as np, itertools
print("EST PEAK: 0.01 GB")
print("=== 1) Poincare identity check: 1 - lam2/lam1 = inf E(f,f)/Var_v(f) ===")
rng=np.random.default_rng(11)
bad=0; tot=0
for trial in range(20):
    n=int(rng.integers(3,9))
    X=rng.standard_normal((n,n))*1.2
    A=np.exp(0.5*(X+X.T)); A=np.maximum(A,1e-14)
    w,V=np.linalg.eigh(A); o=np.argsort(w)[::-1]; w=w[o]; V=V[:,o]
    v=np.abs(V[:,0]); v/=v.sum()
    D=np.diag(v); B=np.linalg.solve(D,A@D); lam1=B[0].sum(); P=B/lam1
    # Poincare constant: inf over f of E(f,f)/Var_v(f), E = <f,(I-P)f>_v
    # generalized eigenvalue problem: (I-P) g = mu (I - 1 v^T) g  with metric v
    Vm=np.diag(v)
    L=Vm@(np.eye(n)-P)
    L=0.5*(L+L.T)   # symmetrize the Dirichlet form (P reversible)
    K=Vm@(np.eye(n)-np.outer(np.ones(n),v))  # variance projector in v-metric
    K=0.5*(K+K.T)
    # solve generalized: L x = mu K x  -> restrict to subspace orthogonal to 1 in v-inner-product
    # use eig of K^{-1/2} L K^{-1/2} on the range; simpler: use scipy generalized eig with the constraint
    from scipy.linalg import eigh
    # project out the constant vector (v-orthogonal complement)
    Q=np.linalg.qr(np.column_stack([np.ones(n), np.eye(n)[:,1:n]]))[0]
    # build v-orthonormal basis of 1^perp
    u=np.ones(n)/np.sqrt(n)
    bas=np.linalg.svd(np.eye(n)-np.outer(u,u))[0][:,:n-1]
    bas=np.linalg.qr(bas)[0]
    Lp=bas.T@L@bas; Kp=bas.T@K@bas
    mu=eigh(Lp,Kp)[0]
    gap_poincare=mu.min()
    r=w[1]/w[0]
    tot+=1
    if abs(gap_poincare-(1-r))>1e-9: bad+=1
    if trial<5:
        print("  n=%-2d  1-lam2/lam1=%.12f  Gap_Poincare=%.12f  diff=%.2e"%(n,1-r,gap_poincare,abs(gap_poincare-(1-r))))
print("  total %d, mismatches: %d"%(tot,bad))
print()
print("=== 2) interaction effect on the gap: 2-spin coupled Ising ===")
print("    T(s,s') = exp(beta*(s1 s1' + s2 s2' + J*(s1 s2 + s1' s2')))")
print("%-8s %-8s %-16s %-16s %-16s"%("beta","J","lam2/lam1","1-lam2/lam1","gap(J)/gap(0)"))
states=np.array([[1,1],[1,-1],[-1,1],[-1,-1]],dtype=float)
for beta in (0.3,1.0,2.0):
    base=None
    for J in (0.0,0.25,0.5,1.0,2.0):
        T=np.zeros((4,4))
        for a in range(4):
            for b in range(4):
                s=states[a]; sp=states[b]
                T[a,b]=np.exp(beta*(s[0]*sp[0]+s[1]*sp[1]+J*(s[0]*s[1]+sp[0]*sp[1])))
        T=0.5*(T+T.T)
        w,V=np.linalg.eigh(T); o=np.argsort(w)[::-1]; w=w[o]; V=V[:,o]
        r=w[1]/w[0]
        g=1-r
        if J==0.0: base=g
        print("%-8.1f %-8.2f %-16.10f %-16.10f %-16.6f"%(beta,J,r,g,g/base if base else float('nan')))
    print()
