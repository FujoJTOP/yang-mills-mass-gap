import numpy as np
print("=== verify: m -> infinity gives a TRIVIAL theory ===")
print()
print("  m_lattice = -ln(lambda_2/lambda_1).  If m -> infinity then lambda_2/lambda_1 -> 0,")
print("  so T becomes RANK ONE:  T -> |Omega><Omega|.")
print("  Then every correlation factorises:  <A T^k B> = <A><B>.  TRIVIAL.")
print()
rng=np.random.default_rng(3)
n=5
X=rng.standard_normal((n,n)); U,_=np.linalg.qr(X)
for m in (0.5,2.0,10.0,50.0):
    E=np.r_[0.0, m, m+1.0, m+2.0, m+3.0][:n]
    T=U@np.diag(np.exp(-E))@U.T
    Om=U[:,0]
    A=0.5*(rng.standard_normal((n,n))+rng.standard_normal((n,n)).T)
    B=0.5*(rng.standard_normal((n,n))+rng.standard_normal((n,n)).T)
    k=3
    Tk=np.linalg.matrix_power(T,k)
    corr=Om@A@Tk@B@Om - (Om@A@Om)*(Om@B@Om)
    print("  m=%-6.1f : lambda2/lambda1=%.3e ; |<A T^k B> - <A><B>| = %.3e"%(m,np.exp(-E[1]),abs(corr)))
print()
print("  => as m grows, the connected correlation -> 0  (the theory factorises = trivial)")
print()
print("=== and why the AREA LAW cannot give the limsup side ===")
print("  the string tension sigma lives in the STATIC-SOURCE sector (two external quarks).")
print("  the mass gap m lives in the ZERO-SOURCE sector (vacuum excitations).")
print("  sigma > 0 does NOT force the zero-source sector to have any finite-energy excitation.")
print("  => (I3f) two-sidedness is indispensable:  liminf = has a gap ; limsup = not trivial.")
