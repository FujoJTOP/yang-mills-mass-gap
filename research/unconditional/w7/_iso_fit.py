import numpy as np
from scipy.optimize import curve_fit
print("EST PEAK: 0.01 GB")
print("=== ISOTROPIC beta_t = beta_s = beta, jm=6, kv=15 ===")
b=np.array([0.5,1.0,1.5,2.0,2.5])
m=np.array([4.1465852127,2.6657528553,1.6036497703,0.8326261831,0.3407071373])
for x,y in zip(b,m): print("  beta=%.1f  ma=%.10f"%(x,y))
print()
print("  sanity: beta=2.5 matches anisotropic beta_s=beta_t=2.5 -> 0.3407071373 OK")
print()
print("=== log-slopes k_eff = -d ln(ma)/d beta  (ACCELERATING?) ===")
for i in range(1,len(b)):
    k=-(np.log(m[i])-np.log(m[i-1]))/(b[i]-b[i-1])
    print("  [%.1f,%.1f] : k_eff=%.4f"%(b[i-1],b[i],k))
print()
print("=== successive ratios ma(b)/ma(b-0.5) ===")
for i in range(1,len(b)): print("  %.1f/%.1f = %.6f"%(b[i],b[i-1],m[i]/m[i-1]))
print()
print("=== fits ===")
def show(name,f,p0):
    try:
        p,_=curve_fit(f,b,m,p0=p0,maxfev=40000)
        pred=f(b,*p); print("  %-28s params=%s  max|resid|=%.3e rms=%.3e"%(name,np.round(p,6),np.max(np.abs(pred-m)),np.sqrt(np.mean((pred-m)**2))))
        return np.max(np.abs(pred-m)),p
    except Exception as e:
        print("  %-28s FAIL"%name); return 1e9,None
show("A exp(-k b)",           lambda x,A,k: A*np.exp(-k*x), [10,1.0])
show("A exp(-k b) b^p",       lambda x,A,k,p: A*np.exp(-k*x)*x**p, [10,1.0,1.0])
show("A exp(-k b^2)",         lambda x,A,k: A*np.exp(-k*x*x), [5,0.6])
show("A exp(-k b^2) b^p",     lambda x,A,k,p: A*np.exp(-k*x*x)*x**p, [5,0.6,1.0])
show("A exp(-k b) + C",       lambda x,A,k,C: A*np.exp(-k*x)+C, [10,1.0,0.0])
show("A exp(-k b^n)",         lambda x,A,k,n: A*np.exp(-k*x**n), [10,1.0,1.0])
print()
print("=== if ma = m*a(beta) with a(beta) ~ exp(-c beta) (asymptotic freedom),")
print("    then the data at large beta should approach a pure exponential.")
print("    local k_eff at [2.0,2.5] = %.4f"%(-(np.log(m[4])-np.log(m[3]))/0.5))
print("    extrapolating exponential with k=%.4f from beta=2.5:"%(-(np.log(m[4])-np.log(m[3]))/0.5))
k=-np.log(m[4]/m[3])/0.5
for x in (3.0,3.5,4.0): print("      beta=%.1f -> ma ~ %.3e"%(x,m[4]*np.exp(-k*(x-2.5))))
