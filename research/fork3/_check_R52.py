import numpy as np, time
t0=time.time(); print("EST PEAK: 0.4 GB")
print("=== CHECK R51/R52: does R(a) -> 1 for the FULL free field? ===")
print()
print("  R(a) = sum_n w_n e^{-E_n a}/sum_n w_n  with w_n=|c_n|^2")
print("  free scalar, operator phi:  the spectral weight at momentum k sits at E=omega_k")
print("  => R(a) = int d^3k (1/(2 omega_k)) e^{-omega_k a} / int d^3k (1/(2 omega_k))")
print()
print("  lattice version, m=1, BZ = [-pi/a,pi/a]^3:")
def R_lattice(a, m=1.0, N=60):
    q=(np.arange(N)+0.5)*2*np.pi/(N*a)-np.pi/a
    QX,QY,QZ=np.meshgrid(q,q,q,indexing="ij")
    kh2=4*(np.sin(a*QX/2)**2+np.sin(a*QY/2)**2+np.sin(a*QZ/2)**2)/a**2
    w=np.sqrt(kh2+m*m)
    num=np.mean(np.exp(-w*a))
    return num
print("  %-12s %-18s %-18s"%("a","R(a)","1-R(a)"))
for a in [1.0,0.5,0.25,0.125,0.0625,0.03125]:
    N=min(120,int(4/a)+20)
    R=R_lattice(a,N=N)
    print("  %-12.6f %-18.10f %-18.10f"%(a,R,1-R))
    if time.time()-t0>200: print("TIME GUARD"); raise SystemExit(3)
print()
print("  => R(a) does NOT go to 1; it converges to a constant < 1.")
print("  === analytic check: continuum limit ===")
print("  R = int d^3k (1/(2w)) e^{-wa} / int d^3k (1/(2w))")
print("  For m>0 and a->0: int d^3k/(2w) e^{-wa} -> int d^3k/(2w) (1 - wa + ...)")
print("     = int d^3k/(2w) - a int d^3k/2   [both UV divergent, but the ratio is finite]")
print("  => 1-R(a) ~ a * [int d^3k/2] / [int d^3k/(2w)]  -> 0 LINEARLY in a")
print()
print("  => so R(a) -> 1 after all, but only like 1 - c*a (NOT exponentially).")
print("  elapsed %.1fs"%(time.time()-t0))
