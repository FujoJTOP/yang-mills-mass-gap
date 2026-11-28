import numpy as np
from scipy.special import ive
print("EST PEAK: 0.05 GB")
# SU(2): chi_j(h) = U_{2j}(x), x = (1/2)tr(h) in [-1,1]
# single-link K_1 kernel in group basis:  F(x) = sum_j t_j (2j+1) U_{2j}(x)
# positivity of F  <=>  K_1 positivity-preserving in group basis
def U(n,x):  # Chebyshev 2nd kind
    return np.sin((n+1)*np.arccos(np.clip(x,-1,1)))/np.sin(np.arccos(np.clip(x,-1,1)))
xs=np.linspace(-1+1e-9,1-1e-9,4001)
print("=== F(x) = sum_{j=0}^{J} t_j (2j+1) U_{2j}(x) ; need F>=0 on [-1,1] ===")
for beta in (0.5,1.0,2.0,2.5,3.0,5.0):
    t=np.array([ive(j+1,beta)/ive(1,beta) for j in range(0,21)])
    for J in (3,6,10,20):
        F=np.zeros_like(xs)
        for j in range(0,J+1):
            F+=t[j]*(2*j+1)*U(2*j,xs)
        print("  beta=%-4.1f J=%-3d  min F=%-14.6e  at x=%-8.5f   F(1)=%+.6f  F(-1)=%+.6f"%(
            beta,J,F.min(),xs[np.argmin(F)],F[-1],F[0]))
    print()
