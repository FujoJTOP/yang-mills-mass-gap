import numpy as np, time
t0=time.time(); print("EST PEAK: 0.02 GB")
print("=== CASE 1:  r in (0, pi/2],  S_max=4 sin^2(r/2),  S_min=sin^2 r ===")
print()
print("  S_max - S_min = 4 sin^2(r/2) - sin^2 r")
print("                = 4 sin^2(r/2) - 4 sin^2(r/2) cos^2(r/2)      [sin r = 2 sin(r/2) cos(r/2)]")
print("                = 4 sin^2(r/2)(1 - cos^2(r/2)) = 4 sin^4(r/2)")
print()
print("  4 S_max S_min = 4 * 4 sin^2(r/2) * sin^2 r = 16 sin^2(r/2) * 4 sin^2(r/2)cos^2(r/2)")
print("                = 64 sin^4(r/2) cos^2(r/2)")
print()
print("  => f(r) = 4 sin^4(r/2) / (64 sin^4(r/2) cos^2(r/2)) = 1/(16 cos^2(r/2))")
print()
r=np.linspace(1e-6,np.pi/2,200001)
Smax=4*np.sin(r/2)**2; Smin=np.sin(r)**2
fn= (Smax-Smin)/(4*Smax*Smin)
fa= 1.0/(16*np.cos(r/2)**2)
print("  numeric vs analytic:")
for rr in [0.2,0.5,0.9,1.2,1.5707963]:
    i=np.argmin(np.abs(r-rr))
    print("    r=%.7f   f_num=%.12f   f_analytic=%.12f   diff=%.2e"%(r[i],fn[i],fa[i],fn[i]-fa[i]))
print()
print("  => f(r) = 1/(16 cos^2(r/2)) is INCREASING on (0,pi/2)  (cos decreases)")
print("     f(0+) = 1/16 = %.6f    f(pi/2) = 1/(16*(1/2)) = 1/8 = %.6f"%(1/16,1/8))
print()
print("=== CASE 2:  r in (pi/2, pi]  -- S_min uses greedy fill ===")
def S_min(r):
    rem=r*r; xs=[]
    for _ in range(4):
        take=min(rem,(np.pi/2)**2); xs.append(np.sqrt(take)); rem-=take
        if rem<=1e-15: break
    while len(xs)<4: xs.append(0.0)
    return sum(np.sin(v)**2 for v in xs)
rr=np.linspace(np.pi/2+1e-9,np.pi,200001)
out=[]
for x in rr:
    sm=4*np.sin(x/2)**2; sn=S_min(x)
    if sn<=1e-14: out.append(0.0); continue
    out.append((sm-sn)/(4*sm*sn))
out=np.array(out)
print("  max f on (pi/2, pi] = %.10f  (vs 1/8 = %.10f)"%(out.max(),1/8))
print("  f at r=pi/2+ = %.8f ; at r=1.8 %.8f ; at r=2.2 %.8f ; at r=pi %.8f"%(
    out[0], out[np.argmin(np.abs(rr-1.8))], out[np.argmin(np.abs(rr-2.2))], out[-1]))
print("  monotone decreasing? decreasing steps = %d of %d"%((np.diff(out)>0).sum(),len(out)-1))
print()
print("  elapsed %.1fs"%(time.time()-t0))
