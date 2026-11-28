import numpy as np, itertools
print("EST PEAK: 0.05 GB")
# d-dimensional torus L^d, lazy simple random walk, uniform pi.
# Analytic: Gap = (1/(2d))(1-cos(2 pi/L)) ~ pi^2/(d L^2)
#           Phi = 1/(2 d L)   (hyperplane cut)
# Check Gap numerically for small tori by Kronecker sum eigenvalues.
def gap_torus(L,d):
    lam=2*np.pi*np.arange(L)/L
    # eigenvalue of the walk = 1/2 + 1/2 * (1/d) sum_i cos(k_i)
    # gap = 1 - max over k!=0 of lambda(k)
    best=-1
    for ks in itertools.product(range(L),repeat=d):
        if all(k==0 for k in ks): continue
        val=0.5+0.5*np.mean([np.cos(lam[k]) for k in ks])
        if val>best: best=val
    return 1-best
print("=== d-dim torus: Phi = 1/(2dL),  Gap = 1 - max lambda ===")
print("%-4s %-6s %-22s %-22s %-14s %-12s"%("d","L","Gap(num)","Gap(analytic pi^2/(dL^2))","Phi","Phi/sqrt(2Gap)"))
for d in (2,3,4):
    for L in (3,4,5):
        if d==4 and L==5: continue
        g=gap_torus(L,d)
        ga=np.pi**2/(d*L**2)
        Phi=1.0/(2*d*L)
        print("%-4d %-6d %-22.10e %-22.10e %-14.10e %-12.6f"%(d,L,g,ga,Phi,Phi/np.sqrt(2*g)))
print()
print("=== constant loss of the Cheeger bound:  Gap / (Phi^2/2)  (analytic) ===")
for d in (2,3,4):
    loss = (np.pi**2/(d)) / ( (1.0/(2*d))**2/2 )   # L-independent
    print("  d=%d :  Gap/(Phi^2/2) = 8 pi^2 d = %.4f"%(d,8*np.pi**2*d))
print()
print("=== KEY: a CONSTANT loss is harmless for GAP-2 ===")
print("  Cheeger gives m_lattice >= Phi^2/2. If Gap = C*a and Phi^2/2 = C*a/(8 pi^2 d),")
print("  then m_lattice >= C*a/(8 pi^2 d) = m_0 * a  with m_0 = C/(8 pi^2 d) > 0.  QED")
print("  => GAP-2 only needs m_0>0, NOT the optimal constant. Constant loss does not matter.")
