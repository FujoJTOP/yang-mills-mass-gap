import numpy as np
from scipy.optimize import curve_fit
print("EST PEAK: 0.01 GB")
bs=np.array([0.5,1.0,1.5,2.0,2.5,3.0])
ma=np.array([1.3196166987,1.0962538524,0.7873149792,0.5224310339,0.3407071373,0.2376395686])
print("data:"); 
for b,m in zip(bs,ma): print("  beta=%.1f  ma=%.10f"%(b,m))
def mse(f,p):
    pred=f(bs,*p); return float(np.max(np.abs(pred-ma))), float(np.sqrt(np.mean((pred-ma)**2)))
forms={
 "exp        A*exp(-k b)":      (lambda b,A,k: A*np.exp(-k*b), [2.1,0.71]),
 "exp+log    A*exp(-k b)*b^p":  (lambda b,A,k,p: A*np.exp(-k*b)*b**p, [2.0,0.7,0.0]),
 "sqrt-exp   A*exp(-k sqrt(b))":(lambda b,A,k: A*np.exp(-k*np.sqrt(b)), [2.0,0.9]),
 "power      A*b^-p":           (lambda b,A,p: A*b**(-p), [1.0,1.0]),
 "gauss-exp  A*exp(-k b^2)":    (lambda b,A,k: A*np.exp(-k*b*b), [1.3,0.25]),
 "exp2       A*exp(-k b)+C":    (lambda b,A,k,C: A*np.exp(-k*b)+C, [2.1,0.71,0.0]),
}
print()
print("%-30s %-12s %-12s %-10s"%("form","max|resid|","rms","nfail"))
best=None
for name,(f,p0) in forms.items():
    try:
        p,_=curve_fit(f,bs,ma,p0=p0,maxfev=20000)
        mx,rms=mse(f,p)
        print("%-30s %-12.3e %-12.3e  %s"%(name,mx,rms,np.round(p,6)))
        if best is None or rms<best[1]: best=(name,rms,f,p)
    except Exception as e:
        print("%-30s FIT-FAIL"%name)
print()
if best:
    name,rms,f,p=best
    print("BEST: %s  rms=%.3e  params=%s"%(name,rms,np.round(p,8)))
print()
print("=== asymptotic-freedom expectation ===")
b0=22.0/(3*(4*np.pi)**2)
print("  SU(2) beta=4/g^2, b0=22/(3(4pi)^2)=%.6f"%b0)
print("  leading: a ~ exp(-beta/(8 b0)) , 1/(8b0)=%.4f"%(1/(8*b0)))
print("  measured k = 0.714  (ratio %.3f)"%(0.714/(1/(8*b0))))
print()
print("=== local log-slope k_eff(beta) = -d ln(ma)/d beta ===")
for i in range(1,len(bs)):
    k=-(np.log(ma[i])-np.log(ma[i-1]))/(bs[i]-bs[i-1])
    print("  beta in [%.1f,%.1f] : k_eff=%.4f"%(bs[i-1],bs[i],k))
