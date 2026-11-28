import numpy as np
from scipy.optimize import curve_fit
print("EST PEAK: 0.01 GB")
b=np.array([0.5,1.0,1.5,2.0,2.5,2.75,3.0])
m6=np.array([4.1465791067,2.6653212278,1.6007195684,0.8224948487,0.3230442745,0.1832939881,0.1000111809])
m5=np.array([4.1465840438,2.6661001479,1.6052255963,0.8362539768,0.3452899715,np.nan,0.1186304273])
print("=== FIXED isotropic data (jm=6, kv=12) ===")
print("%-8s %-18s %-18s %-14s"%("beta","jm=6","jm=5","jm-diff"))
for i,x in enumerate(b):
    d = m6[i]-m5[i] if not np.isnan(m5[i]) else float('nan')
    print("%-8.2f %-18.10f %-18.10f %-14.3e"%(x,m6[i],m5[i],d))
print()
print("  slopes:",np.round(np.diff(m6)/np.diff(b),6))
print("  log-slopes:",np.round(-np.diff(np.log(m6))/np.diff(b),4))
print("  strictly decreasing:",bool(np.all(np.diff(m6)<0)))
print()
print("=== jm-convergence at beta=2 (fixed): jm=5,6,7 ===")
v=[0.8362539768,0.8224948487,0.8180085956]
d1=v[1]-v[0]; d2=v[2]-v[1]; r=d2/d1
print("  ma: %.10f %.10f %.10f"%(v[0],v[1],v[2]))
print("  diffs: %.3e %.3e  ratio=%.4f"%(d1,d2,r))
print("  extrapolated ma(inf,2) = %.8f"%(v[2]+d2*r/(1-r)))
print()
def show(name,f,p0):
    try:
        p,_=curve_fit(f,b,m6,p0=p0,maxfev=80000)
        pred=f(b,*p)
        print("  %-24s p=%s max|r|=%.3e rms=%.3e"%(name,np.round(p,6),np.max(np.abs(pred-m6)),np.sqrt(np.mean((pred-m6)**2))))
    except Exception as e: print("  %-24s FAIL"%name)
print("=== fits (fixed jm=6) ===")
show("A exp(-k b^2) b^p", lambda x,A,k,p: A*np.exp(-k*x*x)*x**p, [4,0.33,-0.25])
show("A exp(-k b)",       lambda x,A,k: A*np.exp(-k*x), [7,1.0])
show("A exp(-k b)+C",     lambda x,A,k,C: A*np.exp(-k*x)+C, [7,0.8,-0.6])
show("A exp(-k b) b^p",   lambda x,A,k,p: A*np.exp(-k*x)*x**p, [7,1.2,0.4])
print()
print("=== linear extrapolation on last k pts ===")
for k in (4,5):
    lo=len(b)-k
    sl=np.polyfit(b[lo:],m6[lo:],1)
    print("  last %d: slope=%.4f zero at beta=%.4f"%(k,sl[0],-sl[1]/sl[0]))
sl=(m6[-1]-m6[-2])/(b[-1]-b[-2]); print("  last interval: slope=%.6f zero at %.4f"%(sl,b[-1]-m6[-1]/sl))
