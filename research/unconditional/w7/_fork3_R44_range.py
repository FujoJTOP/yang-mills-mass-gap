import numpy as np
print("EST PEAK: 0.02 GB")
print("=== recheck fork3's inequality IN THE CORRECT RANGE (B>0) ===")
v=np.linspace(0,1,400001)
A=np.pi**2/4+np.arcsin(np.sqrt(v))**2
B=4/np.pi**2-v/(1+v)
m=B>0
print("  B>0 on v in [0, %.8f]  (S in [1, %.8f])"%(v[m].max(),1+v[m].max()))
lhs=A[m]*B[m]; rhs=1-(np.pi**2/4-1)*v[m]
print("  max(A*B) on {B>0} = %.15f  (<=1 ? %s)"%(lhs.max(),lhs.max()<=1+1e-14))
print("  A*B <= 1-(pi^2/4-1)v on {B>0} ? %s  (worst margin %.3e)"%(
    bool(np.all(lhs<=rhs+1e-12)), np.max(lhs-rhs)))
print()
print("  => fork3's inequality holds exactly where it is used. My global check was invalid.")
print()
print("  === and the B<=0 part is automatic ===")
print("  B<=0 => 1/A >= B trivially (since 1/A>0).  #points with B<=0 : %d"%((~m).sum()))
print()
print("  === full statement ===")
G2=1/(1+v)-1/A
print("  max G_2(S) over S in [1,2] = %.15f  at S=%.8f"%(G2.max(),1+v[G2.argmax()]))
print("  G_2(1) = 1-4/pi^2 = %.15f"%(1-4/np.pi**2))
print("  equal? %s"%(abs(G2.max()-(1-4/np.pi**2))<1e-12))
