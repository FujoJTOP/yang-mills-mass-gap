import numpy as np
from scipy.integrate import quad
print("EST PEAK: 0.05 GB")
print("=== Infinite-volume (continuous spectrum) extension of the equivalence ===")
print("    S(x) = int_0^inf exp(-lam x) d nu(lam) ,  nu >= 0 finite measure")
print("    Claim:  S(x) <= C exp(-m x) for all x>=0   <=>   nu([0,m)) = 0")
print()
print("(A) nu supported on [m,inf): should satisfy the bound")
m=0.7
# continuous density on [m, inf): exponential tail
def measure_A(lo,hi):
    # density exp(-(lam-m)) on [m,inf)
    f=lambda l: np.exp(-(l-m))
    return quad(f,lo,hi)[0]
def S_A(x):
    return quad(lambda l: np.exp(-l*x)*np.exp(-(l-m)), m, m+100)[0]
print("  m=%.2f ; nu = exp(-(lam-m)) dlam on [m,inf)"%m)
print("  %-8s %-20s %-20s %-14s"%("x","S(x)","C exp(-mx)","S <= C e^{-mx}?"))
for x in (0.5,2.0,5.0,10.0):
    S=S_A(x); bnd=np.exp(-m*x)   # C = nu total = 1
    print("  %-8.1f %-20.6e %-20.6e %-14s"%(x,S,bnd,"OK" if S<=bnd*(1+1e-12) else "VIOLATED"))
print()
print("(B) nu has mass BELOW m: should VIOLATE the bound (exponential growth of S/Ce^{-mx})")
eps=0.2
def S_B(x):
    # half mass at 0 (delta), half continuous on [m,inf)
    return 0.5*1.0 + 0.5*quad(lambda l: np.exp(-l*x)*np.exp(-(l-m)), m, m+100)[0]
print("  nu = 0.5*delta_0 + 0.5*(continuous on [m,inf))  => mass below m")
print("  %-8s %-20s %-20s %-20s"%("x","S(x)","exp(-mx)","S/exp(-mx)"))
for x in (1.0,5.0,10.0,20.0,50.0):
    S=S_B(x); b=np.exp(-m*x)
    print("  %-8.1f %-20.6e %-20.6e %-20.4f"%(x,S,b,S/b))
print("  => S/exp(-mx) grows like exp(m x) => NO bound of the form C exp(-m x) exists")
print()
print("=== KEY: the argument uses only  nu >= 0  (reflection positivity), NOT compactness/discreteness ===")
print("    (?) supp nu in [m,inf) => S(x) <= e^{-mx} nu([m,inf)) <= e^{-mx}||O||^2")
print("    (=>) if nu([0,m))>0: pick k with nu([0,m-1/k]) >= nu([0,m))/2 =: c > 0;")
print("         then S(x) >= c exp(-(m-1/k)x) => S/exp(-mx) >= c exp(x/k) -> infinity. Contradiction.")
