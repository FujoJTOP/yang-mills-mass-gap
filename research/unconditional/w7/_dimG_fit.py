import numpy as np
jm=np.arange(1,11,dtype=float)
dG=np.array([5,16,40,85,161,280,456,705,1045,1496],dtype=float)
for deg in (2,3,4,5):
    c=np.polyfit(jm,dG,deg)
    pred=np.polyval(c,jm)
    err=np.max(np.abs(pred-dG))
    print("deg=%d  max|err|=%.3e  coeffs=%s"%(deg,err,np.round(c,10)))
print()
c=np.polyfit(jm,dG,4)
print("quartic fit:",np.round(c,10))
print("as exact fractions:")
from fractions import Fraction
for v in c: print("   ",Fraction(float(v)).limit_denominator(10000))
