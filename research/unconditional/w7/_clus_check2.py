import numpy as np
print("=== CORRECTED test of (c2): A,B must NOT commute with T ===")
rng=np.random.default_rng(5)
ok=0; tot=0
for trial in range(5):
    n=6
    E=np.sort(rng.uniform(0,2.5,n)); E[0]=0.0
    m=E[1]
    X=rng.standard_normal((n,n)); U,_=np.linalg.qr(X)      # T eigenbasis
    T=U@np.diag(np.exp(-E))@U.T
    # random Hermitian A,B in the ORIGINAL basis (generic => not commuting with T)
    Y=rng.standard_normal((n,n)); A=0.5*(Y+Y.T)
    Z=rng.standard_normal((n,n)); B=0.5*(Z+Z.T)
    Om=U[:,0]
    print("  trial %d: gap m = %.6f ; ||A||=%.4f ||B||=%.4f"%(trial,m,np.linalg.norm(A,2),np.linalg.norm(B,2)))
    for k in (1,2,4,8,16):
        Tk=np.linalg.matrix_power(T,k)
        lhs=abs(Om@A@Tk@B@Om - (Om@A@Om)*(Om@B@Om))
        rhs=np.linalg.norm(A,2)*np.linalg.norm(B,2)*np.exp(-m*k)
        tot+=1
        if lhs<=rhs+1e-15: ok+=1
        print("     k=%-3d LHS=%.6e  RHS=%.6e  %s"%(k,lhs,rhs,"OK" if lhs<=rhs+1e-15 else "VIOLATED"))
    print()
print("  => %d/%d satisfied"%(ok,tot))
print()
print("  NOTE: the earlier test had A,B diagonal in T's eigenbasis => LHS=0 trivially.")
print("  Now A,B are generic Hermitian => the inequality is a real test.")
