import numpy as np
print("EST PEAK: 0.4 GB")
print("=== FREE CASE: pointwise O(a^2) bound for the lattice propagator ===")
print("  G_a(p) = 1/(phat^2 + m^2),  phat^2 = sum_mu 4 sin^2(a p_mu/2)/a^2")
print("  diff(p) = G_a(p) - 1/(p^2+m^2)")
print("  claim:  max_p |diff(p)| = C a^2  with C explicit")
a_all=[0.5,0.25,0.125,0.0625,0.03125]
last_ratios=None
for m in [1.0]:
    print()
    print("  m = %.1f"%m)
    print("  %-10s %-14s %-14s %-14s"%("a","max|G_a-G_cont|","/a^2","max|G_a(p)-G_a(Rp)|/a^2"))
    for a in a_all:
        N=48
        # grid over BZ in units where p in [-pi/a, pi/a]
        u=(np.arange(N)+0.5)/N     # in (0,1)
        p=(2*u-1)*np.pi/a
        PX,PY,PZ,PW=np.meshgrid(p,p,p,p,indexing="ij")
        ph2=4*(np.sin(a*PX/2)**2+np.sin(a*PY/2)**2+np.sin(a*PZ/2)**2+np.sin(a*PW/2)**2)/a**2
        p2=PX**2+PY**2+PZ**2+PW**2
        Ga=1.0/(ph2+m*m); Gc=1.0/(p2+m*m)
        d=np.abs(Ga-Gc).max()
        # anisotropy: compare p and a rotation by 45 deg in the (0,1) plane
        # Rp = ( (p0+p1)/sqrt2, (p0-p1)/sqrt2, p2, p3 )  (exact O(4) rotation)
        s=np.sqrt(0.5)
        Q0=s*(PX+PY); Q1=s*(PX-PY)
        ph2R=4*(np.sin(a*Q0/2)**2+np.sin(a*Q1/2)**2+np.sin(a*PZ/2)**2+np.sin(a*PW/2)**2)/a**2
        GaR=1.0/(ph2R+m*m)
        dan=np.abs(Ga-GaR).max()
        print("  %-10.5f %-14.6e %-14.6f %-14.6f"%(a,d,d/a**2,dan/a**2))
    print()
print("  -> both columns should approach CONSTANTS as a->0 (=> O(a^2) uniformly in p)")
print()
print("=== the analytic reason ===")
print("  |G_a - G_cont| = |phat^2 - p^2| / ((phat^2+m^2)(p^2+m^2))")
print("  with phat^2 = p^2 - (a^2/12) sum p_mu^4 + O(a^4)  and  |phat^2| <= 16/a^2 on the BZ")
print("  => for large p the denominator ~ (16/a^2)(p^2) dominates the numerator growth")
print("  => bounded by C a^2 UNIFORMLY in p")
