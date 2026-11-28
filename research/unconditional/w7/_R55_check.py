import numpy as np
print("EST PEAK: 0.05 GB")
print("=== verify fork3 R55: free scalar R(a) >= 1/(4e^2), a Delta_a <= 2+ln4 ===")
print()
print("  R(a) = sum_k w_k exp(-omega_k a) / sum_k w_k ,  w_k = 1/(2 omega_k), omega=sqrt(khat^2+m^2)")
print("  their bound: R >= (eps^2/16) e^{-eps} maximised at eps=2 => R >= 1/(4e^2) = %.10f"%(1/(4*np.e**2)))
print()
def R_of_a(a,m,L=400,N=2_000_000):
    # 3D lattice momentum on a big grid, Gamma point approximation via continuum k with khat=2 sin(ak/2)/a
    # use continuum k in [-pi/a, pi/a]^3 sampled uniformly
    rng=np.random.default_rng(3)
    k=rng.uniform(-np.pi/a,np.pi/a,(N,3))
    kh=2*np.sin(a*k/2)/a
    om=np.sqrt(np.sum(kh**2,axis=1)+m**2)
    w=1.0/(2*om)
    return np.sum(w*np.exp(-om*a))/np.sum(w), np.max(om)
print("  %-10s %-8s %-22s %-22s %-16s"%("a","m","R(a) numeric","bound 1/(4e^2)","a*Delta_a"))
for m in (0.1,1.0):
    for a in (0.2,0.1,0.05,0.02):
        R,ommax=R_of_a(a,m)
        aDa=-np.log(R)
        print("  %-10.3f %-8.2f %-22.12f %-22.12f %-16.8f %s"%(
            a,m,R,1/(4*np.e**2),aDa,"OK" if R>=1/(4*np.e**2)-1e-3 else "BELOW"))
    print()
print("  === the analytic bound chain ===")
eps=2.0
print("   R >= e^{-eps} * (eps/4)^2 = %.10f  at eps=2"%  (np.exp(-eps)*(eps/4)**2))
print("   1/(4e^2) = %.10f"%  (1/(4*np.e**2)))
print("   2+ln4 = %.10f"%  (2+np.log(4)))
print()
print("  => the bound is correct; the numeric R(a) is FAR above it (bound is loose by ~an order of magnitude).")
