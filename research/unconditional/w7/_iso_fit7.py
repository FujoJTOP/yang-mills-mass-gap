import numpy as np
from scipy.optimize import curve_fit
print("EST PEAK: 0.01 GB")
b=np.array([0.5,1.0,1.5,2.0,2.5,2.75,3.0])
m=np.array([4.1465852127,2.6657528553,1.6036497703,0.8326261831,0.3407071373,0.2015943766,0.1184855630])
print("=== ISOTROPIC beta_t=beta_s=beta (jm=6, kv=15) 7 points ===")
for x,y in zip(b,m): print("  beta=%.2f  ma=%.10f"%(x,y))
print()
print("  decrements:",np.round(np.diff(m),6))
print("  slopes    :",np.round(np.diff(m)/np.diff(b),6))
print("  log-slopes:",np.round(-np.diff(np.log(m))/np.diff(b),4))
print()
def show(name,f,p0):
    try:
        p,_=curve_fit(f,b,m,p0=p0,maxfev=80000)
        pred=f(b,*p)
        print("  %-26s p=%s max|r|=%.3e rms=%.3e"%(name,np.round(p,6),np.max(np.abs(pred-m)),np.sqrt(np.mean((pred-m)**2))))
    except Exception as e: print("  %-26s FAIL"%name)
show("A exp(-k b)+C",      lambda x,A,k,C: A*np.exp(-k*x)+C, [7,0.8,-0.6])
show("A exp(-k b)",        lambda x,A,k: A*np.exp(-k*x), [7,1.0])
show("A exp(-k b^2) b^p",  lambda x,A,k,p: A*np.exp(-k*x*x)*x**p, [4,0.33,-0.26])
show("A exp(-k b^2)",      lambda x,A,k: A*np.exp(-k*x*x), [4,0.33])
show("A exp(-k b^2) + C",  lambda x,A,k,C: A*np.exp(-k*x*x)+C, [4,0.33,0])
print()
print("=== linear extrapolation on last k points ===")
for k in (4,5):
    lo=len(b)-k
    sl=np.polyfit(b[lo:],m[lo:],1)
    print("  last %d pts: slope=%.4f  zero at beta=%.4f"%(k,sl[0],-sl[1]/sl[0]))
print()
print("=== last-interval linear ===")
sl=(m[-1]-m[-2])/(b[-1]-b[-2]); print("  slope=%.6f  zero at %.4f"%(sl,b[-1]-m[-1]/sl))
