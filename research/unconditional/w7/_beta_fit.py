import numpy as np
print("EST PEAK: 0.001 GB")
print("=== jm=6 (kv=15) physical-sector m a ===")
d={0.5:1.3196166987,1.0:1.0962538524,1.5:0.7873149792,2.0:0.5224310339}
jm5={0.5:1.31960695,1.0:1.09665574,1.5:0.78895684,2.0:0.52589432}
print("%-8s %-16s %-16s %-12s"%("beta_s","jm=6","jm=5","diff"))
for b in sorted(d): print("%-8.2f %-16.10f %-16.10f %-12.2e"%(b,d[b],jm5[b],d[b]-jm5[b]))
xs=np.array(sorted(d)); ys=np.array([d[b] for b in xs])
print()
print("=== fits of m a(inf,beta_s) ===")
for deg in (1,2,3):
    cf=np.polyfit(xs,ys,deg)
    r=np.roots(cf)
    pos=[x.real for x in r if abs(x.imag)<1e-9 and x.real>0]
    print("deg=%d : coeffs=%s  positive roots=%s"%(deg,np.round(cf,8),[round(p,4) for p in pos]))
print()
print("=== successive slopes ===")
sl=np.diff(ys)/np.diff(xs)
print("  slopes:",np.round(sl,6), "  (decelerating=%s)"%(abs(sl[-1])<abs(sl[0])))
print("  linear extrap from last interval: beta_s* = %.4f"%(xs[-1]-ys[-1]/sl[-1]))
print()
print("=== per-beta_s jm-decrement (jm=5 -> jm=6) ===")
for b in sorted(d): print("  beta_s=%.1f : %+.3e (jm=6 lower = %s)"%(b,d[b]-jm5[b],d[b]<jm5[b]))
