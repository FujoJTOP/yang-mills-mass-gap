import numpy as np
from scipy.optimize import brentq
print("EST PEAK: 0.02 GB")
print("=== CORRECTED: beta = 4/g^2 and 1/g^2 = 2 b0 ln(mu/Lambda) => beta = 8 b0 L ===")
print()
b0=0.046438875836
print("  b0 = %.12f  (for SU(2): 11*2/(48 pi^2))"%(11*2/(48*np.pi**2)))
print("  => beta = 8 b0 L = %.6f * L  (leading order)"%(8*b0))
print()
print("  %-10s %-12s %-16s %-10s"%("L=ln(1/a)","beta=8b0 L","a*Lambda","phase"))
for L in (6.0,8.0,10.0,20.0,50.0,100.0):
    be=8*b0*L
    print("  %-10.1f %-12.4f %-16.4e %-10s"%(L,be,np.exp(-L),"weak" if be>2.2 else "STRONG"))
print()
L0=2.2/(8*b0)
print("  the bulk transition beta_bulk ~ 2.2 sits at L_0 = %.3f  (a0*Lambda = %.4e)"%(L0,np.exp(-L0)))
print("  => for L > L_0 (i.e. a < %.3e/Lambda) we are in the WEAK phase."%np.exp(-L0))
print()
print("  === so the risk is real but avoidable ===")
print("  take a0 small enough that beta(a0) > 2.2 ; then Symanzik applies throughout (0,a0].")
print("  === and note: L_0 = %.2f means a0 ~ 10^-2.6 / Lambda -- the continuum limit" % L0)
print("  (L >> 1) is entirely inside the weak phase.   [T]")
print()
print("  === honesty: my first run used beta = 2 b0 L (off by a factor 4) ===")
print("  that gave beta(L=20) = 1.97 (strong) instead of 7.43 (weak) -- a factor-of-4")
print("  error of exactly the ?9.4 class.  Fixed here.")
