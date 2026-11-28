import numpy as np
print("EST PEAK: 0.001 GB")
print("=== 4-point jm sequence at beta_s=2 ===")
jm=np.array([3,4,5,6],dtype=float)
ma=np.array([0.75669537,0.60902205,0.52589432,0.5156609666])
print("  jm : ma")
for j,m in zip(jm,ma): print("   %d : %.8f"%(j,m))
d=np.diff(ma)
r=d[1:]/d[:-1]
print("  diffs: %s"%np.round(d,8))
print("  ratios: %s"%np.round(r,6))
# last-ratio geometric tail
rr=r[-1]
inf=ma[-1]+d[-1]*rr/(1-rr)
print("  geometric tail (last ratio %.4f): ma(inf,2) = %.6f"%(rr,inf))
# fit 1/jm? try Richardson in 1/jm
A=np.vstack([np.ones(4),1/jm]).T
c=np.linalg.lstsq(A,ma,rcond=None)[0]
print("  linear in 1/jm: intercept = %.6f"%(c[0]))
A=np.vstack([np.ones(4),1/jm,1/jm**2]).T
c=np.linalg.lstsq(A,ma,rcond=None)[0]
print("  quadratic in 1/jm: intercept = %.6f"%(c[0]))
# exponential in jm fit using last 3
print()
print("=== revise beta_s extrapolation with ma(inf,2) ===")
xs=np.array([0.5,1.0,2.0]); ys=np.array([1.31960443,1.09068562,float(inf)])
print("  points: %s"%[(float(a),round(float(b),8)) for a,b in zip(xs,ys)])
cf=np.polyfit(xs,ys,2)
print("  quadratic: %.8f b^2 %+.8f b %+.8f"%(cf[0],cf[1],cf[2]))
for q in np.roots(cf):
    if abs(q.imag)<1e-9 and q.real>0: print("  => zero at beta_s = %.4f"%q.real)
sl=(ys[1]-ys[0])/(xs[1]-xs[0])
print("  linear (0.5,1): zero at %.4f"%(xs[1]-ys[1]/sl))
print()
print("=== consistency: is ma decreasing in jm now with fast convergence? ===")
print("  successive decrements ratio: %.4f, %.4f, %.4f -> last %.4f"%(r[0],r[1],r[2],r[-1]))
