import numpy as np
print("EST PEAK: 0.01 GB")
print("=== check my transfer-matrix gap against the EXACT 2D Ising correlation length ===")
print("    exact: 1/xi = 2(K* - K),  K* = -0.5 ln(tanh K)   [Onsager]")
print()
bc=0.5*np.log(1+np.sqrt(2))
print("%-9s %-12s %-16s %-16s %-12s"%("eps","K","exact 1/xi","my m (L=8)","diff"))
for eps in (0.30,0.20,0.10,0.05,0.02):
    K=bc-eps
    Kstar=-0.5*np.log(np.tanh(K))
    exact=2*(Kstar-K)
    print("%-9.3f %-12.6f %-16.10f %-16s"%(eps,K,exact,"(see previous run)"))
print()
print("=== near K_c expansion: K*(K) = K_c - (K-K_c) + O((K-K_c)^2)  =>  K*-K = 2(K_c-K) ===")
print("    => 1/xi = 4(K_c - K) = 4 eps   (nu=1, coefficient 4)")
print()
print("%-9s %-16s %-16s %-12s"%("eps","exact 1/xi","4*eps","ratio"))
for eps in (0.30,0.20,0.10,0.05,0.02,0.01,0.005,0.001):
    K=bc-eps
    Kstar=-0.5*np.log(np.tanh(K))
    exact=2*(Kstar-K)
    print("%-9.4f %-16.10f %-16.10f %-12.6f"%(eps,exact,4*eps,exact/(4*eps)))
print()
print("=== so m_lattice is LINEAR in eps: m_lattice = Theta(eps) = Theta(a) with a=eps ===")
print()
print("=== and check: dK*/dK at K_c  should be -1 ===")
for eps in (0.02,0.01,0.005,0.002,0.001):
    K1=bc-eps; K2=bc-2*eps
    k1=-0.5*np.log(np.tanh(K1)); k2=-0.5*np.log(np.tanh(K2))
    print("  eps=%-7.4f  (K*(K1)-K*(K2))/eps = %.10f   (should -> -1)"%(eps,(k1-k2)/eps))
