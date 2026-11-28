import numpy as np
print("EST PEAK: 0.001 GB")
jm6={0.5:1.3196166987,1.0:1.0962538524,1.5:0.7873149792,2.0:0.5224310339,2.5:0.3407071373}
jm5={0.5:1.31960695,1.0:1.09665574,1.5:0.78895684,2.0:0.52589432,2.5:0.34528997}
print("=== jm=6 vs jm=5 (physical sector) ===")
print("%-8s %-16s %-16s %-14s"%("beta_s","jm=6","jm=5","jm-dec"))
for b in sorted(jm6): print("%-8.2f %-16.10f %-16.10f %-14.3e"%(b,jm6[b],jm5[b],jm6[b]-jm5[b]))
xs=np.array(sorted(jm6)); ys=np.array([jm6[b] for b in xs])
print()
print("=== jm-decrements grow with beta_s (slower jm-convergence at larger beta_s) ===")
dec=[jm6[b]-jm5[b] for b in sorted(jm6)]
for i,b in enumerate(sorted(jm6)): print("  beta_s=%.1f : %+.3e"%(b,dec[i]))
print("  ratios of |dec|: %s"%np.round(np.abs(np.array(dec[1:])/np.array(dec[:-1])),3))
print()
print("=== slopes of ma(jm=6) ===")
sl=np.diff(ys)/np.diff(xs)
print("  slopes:",np.round(sl,6))
print()
print("=== fits ===")
for deg in (1,2,3):
    cf=np.polyfit(xs,ys,deg); r=np.roots(cf)
    pos=[round(x.real,4) for x in r if abs(x.imag)<1e-9 and x.real>0]
    print("  deg=%d : roots>0 : %s   f(2.5)=%.6f"%(deg,pos,np.polyval(cf,2.5)))
print()
print("  linear from last interval: beta_s* = %.4f"%(xs[-1]-ys[-1]/sl[-1]))
print("  if ma continues decreasing linearly, it reaches 0 near beta_s ~ %.2f"%(xs[-1]-ys[-1]/sl[-1]))
print()
print("=== is the sequence convex/concave? second differences ===")
print("  second diffs:",np.round(np.diff(sl),6))
