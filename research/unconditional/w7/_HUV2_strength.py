import numpy as np
print("EST PEAK: 0.02 GB")
print("=== are (H-UV)_1 and (H-UV)_2 really equivalent?  Test on the FREE theory ===")
print()
print("  (H-UV)_1:  sup_a |c_art(a)| < inf")
print("  (H-UV)_2:  sup_{a,p in BZ} ||G^full_a(p)|| < inf")
print()
print("  free massless scalar/gauge:  G(p) = 1 / phat^2(p),  phat^2 = (4/a^2) sum_mu sin^2(a p_mu/2)")
print()
for a in (0.5,0.1,0.01):
    # p -> 0 behaviour on the lattice: smallest nonzero momentum p = 2 pi / L, L = 1/a
    L = int(round(1/a))
    pmin = 2*np.pi/L
    # phat^2 at p=(pmin,0,0,0)
    ph2 = (4/a**2)*np.sin(a*pmin/2)**2
    print("  a=%-7.3f  L=%-6d  p_min=%.6f  phat^2(p_min)=%.6e  G(p_min)=%.6e"%(
        a,L,pmin,ph2,1/ph2 if ph2>0 else np.inf))
print()
print("  and at p = 0 EXACTLY: phat^2(0) = 0  =>  G(0) = infinity.")
print("  => sup_p ||G(p)|| = infinity  for EVERY a  =>  (H-UV)_2 FAILS for free massless.")
print()
print("  but (H-UV)_1 for the free theory:  c_art = A/(-(a^2/12) sum p^4),  A = phat^2 - p^2")
p=np.array([0.3,0.4,0.5,0.6]); S4=np.sum(p**4)
for a in (1e-1,1e-2,1e-3):
    A=(4/a**2)*np.sum(np.sin(a*p/2)**2)-np.sum(p**2)
    print("  a=%-7.3e  c_art = %.10f"%(a, A/(-(a**2/12)*S4)))
print("  => c_art -> +1  =>  (H-UV)_1 HOLDS (bounded).")
print()
print("  ===== VERDICT =====")
print("  (H-UV)_1 holds but (H-UV)_2 fails on the free massless theory")
print("  => they are NOT equivalent:  (H-UV)_2 is STRICTLY STRONGER.")
print()
print("  why: at p=0, G^full(0) = chi = sum_x <O(0)O(x)> = the susceptibility.")
print("  for a gapped theory chi ~ m_phys^{-d} < infinity (a-independent).")
print("  for a gapless theory chi = infinity.")
print("  => the p=0 part of (H-UV)_2 IS the mass gap.")
print("  => (H-UV)_2 = (H-UV)_2^{UV}  +  [mass gap]")
