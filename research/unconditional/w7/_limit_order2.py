import numpy as np
print("EST PEAK: 0.001 GB")
print("=== CORRECT limit order: jm -> inf first (fixed beta_s), then beta_s -> inf ===")
print("    geometric tail: inf = v2 + d2*r/(1-r),  r = d2/d1)")
print()
data={0.5:[1.32260186,1.31969128,1.31960695],
      1.0:[1.15532567,1.11033018,1.09665574],
      2.0:[0.75669537,0.60902205,0.52589432]}
print("%-8s %-13s %-13s %-13s %-8s %-16s"%("beta_s","jm=3","jm=4","jm=5","r","jm->inf"))
ext={}
for bs in sorted(data):
    v=data[bs]; d1=v[1]-v[0]; d2=v[2]-v[1]; r=d2/d1
    inf=v[2]+d2*r/(1-r)
    ext[bs]=inf
    print("%-8.2f %-13.8f %-13.8f %-13.8f %-8.4f %-16.8f"%(bs,v[0],v[1],v[2],r,inf))
print()
xs=np.array(sorted(ext)); ys=np.array([ext[b] for b in xs])
print("  (beta_s, ma(inf)) = %s"%[(float(x),round(float(y),8)) for x,y in zip(xs,ys)])
c=np.polyfit(xs,ys,2)
print("  quadratic: %.8f b^2 %+.8f b %+.8f = 0"%(c[0],c[1],c[2]))
for r_ in np.roots(c):
    if abs(r_.imag)<1e-9 and r_.real>0:
        print("  => m a(inf,beta_s) = 0 at beta_s = %.4f"%r_.real)
print()
print("  linear (2 pts 0.5,1): zero at beta_s = %.4f"%(xs[1]-ys[1]/((ys[1]-ys[0])/(xs[1]-xs[0]))))
print()
print("=== consistency check: does ma decrease monotonically in beta_s at each jm? ===")
for jm_i in range(3):
    vals=[data[b][jm_i] for b in sorted(data)]
    print("  jm=%d : %s  decreasing=%s"%(jm_i+3,[round(x,6) for x in vals],vals[0]>vals[1]>vals[2]))
print()
print("=== also check monotone in jm at each beta_s ===")
for b in sorted(data):
    v=data[b]; print("  beta_s=%.1f : %s  decreasing=%s"%(b,[round(x,6) for x in v],v[0]>v[1]>v[2]))
