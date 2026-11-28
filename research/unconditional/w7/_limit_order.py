import numpy as np
print("EST PEAK: 0.001 GB")
print("=== CORRECT limit order: jm -> infinity FIRST (fixed beta_s), then beta_s -> infinity ===")
print()
print("Data: m a(beta_s, jm) from rounds 283-286 (physical / gauge-invariant sector)")
data={0.5:[(3,1.32260186),(4,1.31969128),(5,1.31960695)],
      1.0:[(3,1.15532567),(4,1.11033018),(5,1.09665574)],
      2.0:[(3,0.75669537),(4,0.60902205),(5,0.52589432)]}
print("%-8s %-14s %-14s %-14s %-16s"%("beta_s","jm=3","jm=4","jm=5","jm->inf (extrap)"))
ext={}
for bs in sorted(data):
    v=[x[1] for x in data[bs]]
    d1=v[1]-v[0]; d2=v[2]-v[1]
    ratio=d2/d1 if d1!=0 else 0
    inf=v[2]-d2*ratio/(1-ratio) if abs(ratio)<1 else float('nan')
    ext[bs]=inf
    print("%-8.2f %-14.8f %-14.8f %-14.8f %-16.8f"%(bs,v[0],v[1],v[2],inf))
print()
print("=== now beta_s -> infinity of the jm-extrapolated values ===")
xs=np.array(sorted(ext)); ys=np.array([ext[b] for b in xs])
print("  (beta_s, m a(inf,beta_s)) = %s"%[(float(x),round(float(y),8)) for x,y in zip(xs,ys)])
c=np.polyfit(xs,ys,2)
print("  quadratic fit: %.8f b^2 + %.8f b + %.8f"%(c[0],c[1],c[2]))
roots=np.roots(c)
print("  roots: %s"%np.round(roots,6))
for r in roots:
    if r.real>0: print("  => m a = 0 at beta_s = %.4f"%r.real)
print()
print("=== sanity: differences and ratios ===")
print("  f(0.5)=%.6f f(1)=%.6f f(2)=%.6f"%(ys[0],ys[1],ys[2]))
print("  diffs: %.6f , %.6f   (accelerating decrease)"%(ys[1]-ys[0],ys[2]-ys[1]))
print()
print("=== if only 2 points (0.5,1): linear -> zero at beta_s=? ===")
sl=(ys[1]-ys[0])/(xs[1]-xs[0])
print("  slope=%.6f  zero at beta_s=%.4f"%(sl, xs[1]-ys[1]/sl))
