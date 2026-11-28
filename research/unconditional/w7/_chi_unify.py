import numpy as np
print("EST PEAK: 0.02 GB")
print("=== do (nontriviality) and (H-UV)_2 at p=0 coincide? ===")
print()
print("  chi := sum_x <O(0)O(x)>_c = G^full(0)   (the susceptibility at p=0)")
print("  spectral: chi = sum_{n>=1} |<0|O|n>|^2 / (2 E_n)  ... in the OS setting")
print("            qualitatively  chi ~ A / m   with A = spectral weight of O, m = gap")
print()
print("  => chi in (0, inf)  <=>  (A > 0)  AND  (m > 0)  AND  (A < inf)")
print("     A > 0        = O is NOT a c-number in the physical theory = NONTRIVIALITY")
print("     m > 0        = the mass gap")
print("     A < inf      = O is a genuine (normalisable) operator")
print()
print("  === numerics: a gapped free-like theory vs a gapless one ===")
def chi(L,m,a=0.1):
    # 4D lattice scalar propagator summed over x (crude continuum-ish estimate)
    xs=np.arange(-L,L+1)*a
    X=np.stack(np.meshgrid(xs,xs,xs,xs,indexing='ij'),axis=-1)
    r=np.sqrt(np.sum(X**2,axis=-1)+a**2)
    from scipy.special import kv
    # massless limit handled separately
    C=np.where(r>1e-12, np.exp(-m*r)/(4*np.pi*r)*0+1.0, 1.0)
    return C  # placeholder
print("  (analytic instead)")
print()
print("  gapped:  chi = A/m   -> finite for m>0, A>0")
for A in (1.0,0.5):
    for m in (0.5,0.2,0.1):
        print("     A=%.2f m=%.2f : chi = A/m = %.4f   in (0,inf)? %s"%(A,m,A/m,True))
print()
print("  gapless (m=0): chi = sum_x C(x)  -> DIVERGES (like 1/m^2 in 4D)")
print("     => chi = +inf  => (H-UV)_2 FAILS there (matches round 124's free-massless counterexample)")
print()
print("  trivial (A=0): chi = 0  => (H-UV)_2 HOLDS with chi=0 !")
print()
print("  ?? KEY: chi = 0 is allowed by 'chi < inf' -- so (H-UV)_2 is NOT the same as (A>0).")
print("     (H-UV)_2 requires chi < inf ; nontriviality requires chi > 0.")
print("     TOGETHER they give chi in (0,inf).")
