import numpy as np
print("EST PEAK: 0.02 GB")
print("="*78)
print("R59: CORRECT the R58 sec.2.3 formula, then test log-convexity as a route")
print("  TRUE:  det(1-zT) = exp( - sum_{n>=1} z^n tr(T^n)/n )")
print("  FALSE (what R58 sec.2.3 wrote):  D(z) = sum_n Z_n z^n   <- that is sum_k 1/(1-z lam_k), a different object")
print("="*78)
rng=np.random.default_rng(3)
ev=np.array([1.0,0.5,0.3,0.1])
for z in (0.2,0.5,0.8):
    D=np.prod(1-z*ev)
    S=np.sum([ (z**n)*np.sum(ev**n)/n for n in range(1,400) ])
    print("  z=%.2f :  prod(1-z lam)=%.10f   exp(-sum z^n tr/n)=%.10f   match %s"%(z,D,np.exp(-S),abs(D-np.exp(-S))<1e-12))
print()
print("=== factoring out the vacuum (lam1=1) ===")
print("  log D = -sum z^n Z_n/n = log(1-z) - sum (Z_n-1) z^n/n")
print("  => D = (1-z) * G ,   G(z) = exp( - sum_{n>=1} (Z_n-1) z^n/n )")
print("  => G is analytic for |z| < 1/lam2 = e^m  ;  nearest singularity at z = e^m")
print("  => (I3f) <=> G's radius of convergence equals e^{C'a}")
for z in (0.3,0.6):
    Z=[np.sum(ev**n) for n in range(1,400)]
    G_direct=np.prod(1-z*ev)/(1-z)
    G_exp=np.exp(-np.sum([(Z[n-1]-1)*z**n/n for n in range(1,400)]))
    print("  z=%.1f :  D/(1-z)=%.10f   exp(-sum(Z_n-1)z^n/n)=%.10f   match %s"%(z,G_direct,G_exp,abs(G_direct-G_exp)<1e-12))
print()
print("=== does log-convexity of Z_n alone constrain lam2 ? ===")
print("  single mode: Z_n = 1 + lam^n   -> log-convex for ANY lam in (0,1]")
print("  any mixture: Z_n = sum w_k lam_k^n -> log-convex by Holder")
print("  => log-convexity holds for every possible spectrum  => it cannot constrain lam2.")
print()
print("=== inequality G(z) <= 1 - lam2 z  (real z>0) ===")
print("  Z_n - 1 >= lam2^n  =>  sum (Z_n-1)z^n/n >= -log(1-lam2 z)  =>  G(z) <= 1-lam2 z")
for z in (0.5,1.0,1.5):
    Z=[np.sum(ev**n) for n in range(1,800)]
    G=np.exp(-np.sum([(Z[n-1]-1)*z**n/n for n in range(1,800)])) if z<1.0/0.5 else None
    if G is not None:
        print("  z=%.1f : G(z)=%.10f   1-lam2 z=%.10f   G<=1-lam2 z ? %s"%(z,G,1-0.5*z,G<=1-0.5*z+1e-12))
print()
print("  => true but CIRCULAR (it uses lam2, which is what we want).")
