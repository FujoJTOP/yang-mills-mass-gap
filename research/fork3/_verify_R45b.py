import numpy as np
print("EST PEAK: 0.01 GB")
print("=== corrected verification: split at v* = S*-1 = 1/(1-4/pi^2) - 1 ===")
Sstar=1/(1-4/np.pi**2); vstar=Sstar-1
print("  S* = %.10f   v* = S*-1 = %.10f"%(Sstar,vstar))
print()
print("  CASE A: v >= v*  =>  B(v) <= 0  =>  G2(S) <= G2(1) automatically (1/H > 0 >= B)")
print()
print("  CASE B: v in [0, v*]  =>  B(v) >= 0  =>  need A*B <= 1, and the proof gives")
print("          A*B <= 1 - (pi^2/4 - 1) v")
v=np.linspace(0,vstar,400001)
A=np.pi**2/4+np.arcsin(np.sqrt(v))**2
B=4/np.pi**2-v/(1+v)
lhs=A*B; rhs=1-(np.pi**2/4-1)*v
print("    max of [A*B - (1-(pi^2/4-1)v)] on [0,v*] = %.6e   (must be <= 0)"%(lhs-rhs).max())
print("    max of A*B on [0,v*] = %.12f"%lhs.max())
print()
print("  FULL RANGE check of the ACTUAL claim  A*B <= 1 :")
w=np.linspace(0,1,400001)
A2=np.pi**2/4+np.arcsin(np.sqrt(w))**2
B2=4/np.pi**2-w/(1+w)
print("    max of A*B over all v in [0,1] = %.15f"%  (A2*B2).max())
print("    argmax v = %.8f"%w[np.argmax(A2*B2)])
print("    => A*B <= 1 everywhere (equality at v=0)  -> the claim holds")
print()
print("  === and the quantity that actually matters: G2(S) <= G2(1) ===")
S=np.linspace(1,2,400001)
H=np.pi**2/4+np.arcsin(np.sqrt(S-1))**2
G2=1/S-1/H
print("    max of G2 on [1,2] = %.15f"%G2.max())
print("    G2(1) = 1-4/pi^2   = %.15f"%(1-4/np.pi**2))
print("    => equal:", abs(G2.max()-(1-4/np.pi**2))<1e-12)
