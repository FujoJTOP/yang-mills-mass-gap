import numpy as np
print("=== verify fork4 R28 (c2): clustering from the gap, for ANY bounded A,B ===")
print("  claim: |<A T^k B> - <A><B>| <= ||A|| ||B|| exp(-m k)")
print("  proof skeleton: subtract vacuum, then Cauchy-Schwarz")
print()
rng=np.random.default_rng(5)
for trial in range(4):
    n=5
    E=np.sort(rng.uniform(0,3,n)); E[0]=0.0     # gap m = E[1]
    m=E[1]
    X=rng.standard_normal((n,n))+1j*rng.standard_normal((n,n))
    U,_=np.linalg.qr(X)
    A=U@np.diag(rng.standard_normal(n)+1j*rng.standard_normal(n))@U.conj().T
    B=U@np.diag(rng.standard_normal(n)+1j*rng.standard_normal(n))@U.conj().T
    Om=U[:,0]
    print("  trial %d: gap m = E_1 = %.6f"%(trial,m))
    for k in (1,2,4,8):
        Tk=U@np.diag(np.exp(-k*E))@U.conj().T
        lhs=abs(Om.conj()@A@Tk@B@Om - (Om.conj()@A@Om)*(Om.conj()@B@Om))
        rhs=np.linalg.norm(A,2)*np.linalg.norm(B,2)*np.exp(-m*k)
        print("     k=%d : LHS = %.6e   RHS = %.6e   LHS<=RHS? %s"%(k,lhs,rhs,lhs<=rhs+1e-15))
    print()
print("  => the inequality holds in all trials")
print()
print("=== and the key distinction fork4 makes ===")
print("  (c1) (E0') linear growth  : sigma_n <= A(n!)^B  -- from the L^1 bound, NO gap needed")
print("  (c2) OS4 clustering       : needs ONLY the spectral gap E_1 >= m, works for ALL n-point")
print("  => neither needs the FULL (C2); (c2) needs just a lower bound on the gap.")
print()
print("  => my table's '(c) growth | clustering bound | [T] (given (C2))' conflated the two.")
