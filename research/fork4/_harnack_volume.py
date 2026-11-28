import numpy as np
print("EST PEAK: 0.01 GB")
print("="*76)
print("R57: HARNACK route -- is the positivity-improvement constant volume-uniform?")
print("="*76)
print("  kernel K(g,g') = prod_{l=1}^{N} exp(beta_t * c_l),  c_l = half-trace in [-1,1]")
print("  Harnack oscillation of K:  osc = sup K / inf K = exp(2 beta_t N)")
print()
print("%-6s %-8s %-16s %-16s %s"%("L","N=4L^4","osc = exp(2 beta_t N)","beta_t", "vacuous?"))
for L in (1,2,3,4):
    N=4*L**4
    for bt in (1.0,2.0,3.0):
        v=2*bt*N
        print("%-6d %-8d exp(%-14.1f) %-16.1f %s"%(L,N,v,bt,"YES (huge)" if v>20 else "no"))
print()
print("  even at L=1, N=4, beta_t=1: osc = exp(8) = %.1f"%np.exp(8))
print("  at L=2, N=64, beta_t=2: osc = exp(256) = 10^%.1f"%(256/np.log(10)))
print()
print("  => the Harnack / Birkhoff / Krein-Rutman constants are exp(+c N), i.e. volume-EXPONENTIAL.")
print("  => any 'positivity-improving norm' bound on the gap is vacuous at weak coupling.")
print()
print("=== and the OTHER family (linear functionals / test objects) ===")
print("  L14: m = -ln sup_{A,B} |<A T B>_c|/(||A|| ||B||)  is a MAX")
print("  => every 'evaluate some quantity' route gives m UPPER bounds only.")
print()
print("=== two families, both fail ===")
print("  A. linear functional / test object  -> UPPER bound only  (L14)")
print("  B. positivity/contractivity norm    -> volume-exponential (this round)")
