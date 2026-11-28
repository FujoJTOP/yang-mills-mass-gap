import numpy as np
print("EST PEAK: 0.02 GB")
print("=== locate the 13 points with g'<0 ===")
a=np.linspace(1e-6,np.pi/2,400001)
num=np.sin(a)**3-a**3*np.cos(a)
gp=2*num/(a**3*np.sin(a)**3)
bad=np.where(gp<0)[0]
print("  #bad = %d"%len(bad))
for i in bad[:20]:
    print("   a=%.10e  sin^3-a^3cos=%.6e  g'=%.6e"%(a[i],num[i],gp[i]))
print()
print("  => the numerator values at those points:")
print("     ",num[bad[:10]])
print("  relative size vs the scale sin^3 a ~ a^3 :")
print("     ",num[bad[:10]]/a[bad[:10]]**3)
print()
print("  === recompute the numerator in higher precision at one bad point ===")
import mpmath as mp
if len(bad):
    i=bad[0]; av=mp.mpf(float(a[i]))
    mp.mp.dps=40
    v=mp.sin(av)**3-av**3*mp.cos(av)
    print("  a = %.12e ; 40-digit numerator = %.6e"%  (float(av),float(v)))
print()
print("  === check sin^3 a > a^3 cos a with a SERIES-based evaluation ===")
# sin^3 a - a^3 cos a ; use small-a series: a^7/15 - a^9/... 
print("  series: F(a) = a^7/15 - a^9/... ; let us verify F>0 on a grid using mpmath at 30 digits")
mp.mp.dps=30
mn=None; amn=None
for av in np.linspace(1e-6,np.pi/2,2001):
    v=float(mp.sin(mp.mpf(av))**3-mp.mpf(av)**3*mp.cos(mp.mpf(av)))
    if mn is None or v<mn: mn=v; amn=av
print("  min over 2001 points (30 digits) = %.6e  at a=%.10f"%(mn,amn))
