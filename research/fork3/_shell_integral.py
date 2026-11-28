import numpy as np
from scipy.integrate import quad
print("EST PEAK: 0.01 GB")
print("=== (H-1a): one-loop shell integral for a dim-6 operator coefficient ===")
print()
print("Sharp-cutoff (Wilson) shell: momenta in [Lambda/2, Lambda].")
print("One-loop correction to the coefficient of a dim-6 operator:")
print("   delta ~ g^2 * int_shell d^4k/(2pi)^4 * 1/(k^2)^2   (vertex factor O(1))")
print()
print("compute it exactly:")
print("   int_{Lambda/2<|k|<Lambda} d^4k/(2pi)^4 1/k^4")
print("   = (1/(2pi)^4) * |S^3| * int_{Lambda/2}^{Lambda} k^3 dk / k^4")
print("   = (1/(2pi)^4) * 2 pi^2 * ln 2")
print("   = ln2/(8 pi^2)")
val=np.log(2)/(8*np.pi**2)
print("   = %.12f"%val)
print()
# numeric verification
def integrand(k):
    # surface area of S^3 of radius k is 2 pi^2 k^3 ; /(2pi)^4 ; times 1/k^4
    return 2*np.pi**2*k**3/(2*np.pi)**4/k**4
Lam=1.0
num=quad(integrand, Lam/2, Lam, limit=200)[0]
print("   numeric  = %.12f   (relative diff %.2e)"%(num,abs(num-val)/val))
print()
print("=== => kappa for the sharp-cutoff version ===")
kappa=val
print("   kappa = ln2/(8 pi^2) = %.10f"%kappa)
S=8.5102718007
print("   S (from R10)         = %.10f"%S)
print("   exp(kappa*S)         = %.10f"%np.exp(kappa*S))
print("   c_art^(0) = 1/12     = %.10f"%(1/12))
print("   => sup_a |c_art(a)| <= %.10f"%(np.exp(kappa*S)/12))
print()
print("=== compare with the naive 1/(4pi)^2 estimate (R10) ===")
print("   1/(4pi)^2 = %.10f   vs  ln2/(8pi^2) = %.10f   ratio = %.4f"%(1/(4*np.pi)**2, kappa, kappa/(1/(4*np.pi)**2)))
print()
print("=== the resulting GAP-1 closure chain ===")
print("   (H-1a) sharp-cutoff:  kappa = %.6f  =>  sup|c_art| <= %.6f"%(kappa,np.exp(kappa*S)/12))
print("   lattice version:      kappa = C * ln2/(8pi^2) with C = O(1) (vertex/lattice factor)")
print("   non-perturbative (H-1b): still open")
