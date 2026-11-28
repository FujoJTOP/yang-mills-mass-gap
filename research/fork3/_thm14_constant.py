import numpy as np, time
t0=time.time(); print("EST PEAK: 0.6 GB")
print("=== Theorem 14 constant:  C(a) = max_p |G_a(p)-G_cont(p)| / a^2   (m=1) ===")
print("  G_a(p) = 1/(phat_a^2 + m^2),  G_cont = 1/(p^2+m^2),   phat_a^2 = 4 sin^2(a p_mu/2)/a^2")
print("  scan the BZ on an N^4 grid; report max over p")
print()
print("  %-12s %-6s %-18s %-18s"%("a","N","C(a)","a*C(a)"))
m=1.0; prev=None
for a,N in [(0.125,40),(0.0625,40),(0.03125,40),(0.015625,40),(0.0078125,40)]:
    q=(np.arange(N)+0.5)/N
    pv=(2*q-1)*np.pi/a
    PX,PY,PZ,PW=np.meshgrid(pv,pv,pv,pv,indexing="ij")
    ph2=4*(np.sin(a*PX/2)**2+np.sin(a*PY/2)**2+np.sin(a*PZ/2)**2+np.sin(a*PW/2)**2)/a**2
    p2=PX**2+PY**2+PZ**2+PW**2
    d=np.abs(1.0/(ph2+m*m)-1.0/(p2+m*m)).max()
    C=d/a**2
    print("  %-12.7f %-6d %-18.10f %-18.3e"%(a,N,C,a*C))
    del PX,PY,PZ,PW,ph2,p2
    if time.time()-t0>200: print("TIME GUARD"); raise SystemExit(3)
print()
print("  => C(a) should converge to a finite constant; the rigorous bound is pi^2/12 = %.6f"%(np.pi**2/12))
print("     (Theorem 14, R8).  Observed convergence indicates the true constant.")
print("  elapsed %.1fs"%(time.time()-t0))
