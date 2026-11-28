import numpy as np
print("=== which side does the variational principle give? ===")
print()
print("  T Hermitian, eigenvalues lam_1 >= lam_2 >= ... ; Omega = eigenvector of lam_1.")
print("  For ANY unit phi with phi perp Omega:")
print("     R(phi) = <phi|T|phi> = sum_{k>=2} |c_k|^2 lam_k <= lam_2     (since lam_k <= lam_2)")
print("  => lam_2 >= R(phi)  for every trial phi  =>  lam_2 >= sup_phi R(phi)")
print("  => m = -ln lam_2 <= -ln R(phi)     : an UPPER bound on m  (the limsup side)")
print()
rng=np.random.default_rng(17)
for trial in range(4):
    n=6
    X=rng.standard_normal((n,n)); U,_=np.linalg.qr(X)
    lam=np.sort(rng.uniform(0.05,1.0,n))[::-1]; lam[0]=1.0
    T=U@np.diag(lam)@U.T; Om=U[:,0]
    # sup over phi perp Omega of R(phi) should equal lam_2
    # take phi in the span of {U_2,...,U_n}
    Q=U[:,1:]
    M=Q.T@T@Q
    ev=np.linalg.eigvalsh(M)[::-1]
    # random trials
    best=-1
    for _ in range(20000):
        c=rng.standard_normal(n-1); c/=np.linalg.norm(c)
        phi=Q@c
        R=phi@T@phi
        best=max(best,R)
    print("  trial %d: lam_2 = %.10f ; sup over 20000 random phi = %.10f ; sup over the whole subspace = %.10f"%(
        trial,lam[1],best,ev[0]))
print()
print("  => sup_{phi perp Omega} R(phi) = lambda_2 EXACTLY")
print("     (random sampling undershoots; the full subspace max attains it)")
print()
print("  CONCLUSION: the variational principle gives lam_2 >= R(phi), i.e. an UPPER bound on m.")
print("  => it gives the limsup side (non-triviality), NOT the liminf side (the gap itself).")
print("  => fork4 R2 ?3 was right; I momentarily had the inequality backwards.")
