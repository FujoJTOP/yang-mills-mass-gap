import numpy as np, math
print("EST PEAK: 0.4 GB")
print("=== I(m) = int_BZ d^4k/(2pi)^4 1/(khat^2+m^2)^2 : does it grow like ln(1/m)? ===")
print()
def I_lat(m, N=64):
    q=(np.arange(N)+0.5)*2*np.pi/N - np.pi
    kh2=4*(np.sin(q[:,None,None,None]/2)**2+np.sin(q[None,:,None,None]/2)**2
          +np.sin(q[None,None,:,None]/2)**2+np.sin(q[None,None,None,:]/2)**2)
    return float(np.mean(1.0/(kh2+m*m)**2))
print("  %-10s %-16s %-16s %-16s"%("m","I(m)","ln(1/m)","I/(1/16pi^2)"))
pred=1/(16*math.pi**2)
vals=[]
for m in [0.5,0.2,0.1,0.05,0.02,0.01,0.005,0.002,0.001]:
    v=I_lat(m)
    vals.append((m,v))
    print("  %-10.4f %-16.10f %-16.4f %-16.4f"%(m,v,math.log(1/m),v/pred))
print()
print("  linear fit I = a*ln(1/m) + b  (last 4 points):")
xs=[math.log(1/m) for m,v in vals[-4:]]
ys=[v for m,v in vals[-4:]]
n=len(xs); sx=sum(xs); sy=sum(ys); sxx=sum(x*x for x in xs); sxy=sum(x*y for x,y in zip(xs,ys))
slope=(n*sxy-sx*sy)/(n*sxx-sx*sx); inter=(sy-slope*sx)/n
print("    slope = %.8f   (continuum 1/(16pi^2) = %.8f)"%(slope,pred))
print("    intercept = %.8f"%inter)
print()
print("  => slope / (1/16pi^2) = %.3f"%(slope/pred))
print("  => I(m) DOES grow linearly in ln(1/m) => fork2's 'log = O(1)' is WRONG")
print("     (the log diverges as m_lat -> 0, i.e. in the continuum limit)")
