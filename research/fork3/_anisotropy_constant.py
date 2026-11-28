import numpy as np, time
t0=time.time(); print("EST PEAK: 0.04 GB")
print("=== exact limit of the ANISOTROPY  max |G_a(p)-G_a(p')|/a^2  with |p|=|p'| ===")
print()
print("  x = a p /2 ,  S(x) = sum sin^2 x_mu ;   G_a = a^2/(4S + a^2 m^2)")
print("  => |G_a(p)-G_a(p')|/a^2 -> |S-S'| / (4 S S')   at fixed |x|=|x'|")
print()
print("  for fixed r=|x|:  S is SCHUR-CONCAVE in x (sin^2 concave on [0,pi/2])")
print("    => S_max = 4 sin^2(r/2)  (equal components)")
print("       S_min = sin^2(r)      (one component carries all of r)")
print()
r=np.linspace(1e-6,np.pi,400001)
Smax=4*np.sin(r/2)**2
Smin=np.sin(r)**2
f=np.abs(Smax-Smin)/(4*Smax*Smin)
j=np.argmax(f)
print("  max over r in (0,pi):  A_inf = %.12f   at r = %.8f (= %.6f pi)"%(f[j],r[j],r[j]/np.pi))
print()
print("  check values:")
for rr in [0.5,1.0,1.5,2.0,2.5,3.0]:
    i=np.argmin(np.abs(r-rr))
    print("    r=%.3f  S_max=%.8f  S_min=%.8f  f=%.10f"%(rr,Smax[i],Smin[i],f[i]))
print()
print("=== direct lattice check (the same thing computed from the lattice propagator) ===")
m=1.0
for a in [0.125,0.0625,0.03125]:
    N=48
    q=(np.arange(N)+0.5)/N
    pv=(2*q-1)*np.pi/a
    # compare p=(t,0,0,0) with p'=(t/2,t/2,t/2,t/2): same |p| but different lattice dir
    best=0; bestarg=None
    for t in np.linspace(0.1,3.0,400):
        p1=np.array([t,0,0,0.0]); p2=np.full(4,t/2)
        def G(p):
            ph2=4*np.sum(np.sin(a*p/2)**2)/a**2
            return 1.0/(ph2+m*m)
        d=np.abs(G(p1)-G(p2))/a**2
        if d>best: best=d; bestarg=t
    print("    a=%-9.5f  max_t |G_a(axis)-G_a(diag)|/a^2 = %.8f  at t=%.4f"%(a,best,bestarg))
    if time.time()-t0>200: print("TIME GUARD"); raise SystemExit(3)
print()
print("  elapsed %.1fs"%(time.time()-t0))
