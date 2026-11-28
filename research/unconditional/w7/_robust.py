import numpy as np
print("EST PEAK: 0.01 GB")
b=np.array([0.5,1.0,1.5,2.0,2.5,2.75,3.0])
m=np.array([4.1465791067,2.6653212278,1.6007195684,0.8224948487,0.3230442745,0.1832939881,0.1000111809])
print("=== robustness of beta_c: many windows x methods ===")
xs=[]; ys=[]
for lo in range(0,5):
    for k in (3,4,5):
        hi=lo+k
        if hi>len(b): continue
        bb=b[lo:hi]; mm=m[lo:hi]
        if len(bb)<3: 
            sl=np.polyfit(bb,mm,1); 
            xs.append("lin[%g,%g]"%(bb[0],bb[-1])); ys.append(-sl[1]/sl[0]); continue
        sl=np.polyfit(bb,mm,1); z=-sl[1]/sl[0]
        xs.append("lin[%.1f,%.1f]"%(bb[0],bb[-1])); ys.append(z)
print("%-22s %-10s"%("window","beta_c(linear)"))
for a,c in zip(xs,ys): print("%-22s %-10.4f"%(a,c))
print()
print("  linear estimates: min=%.4f max=%.4f median=%.4f"%(min(ys),max(ys),float(np.median(ys))))
print()
print("=== last-interval slope & log-slope ===")
for i in range(len(b)-1):
    s=(m[i+1]-m[i])/(b[i+1]-b[i])
    k=-(np.log(m[i+1])-np.log(m[i]))/(b[i+1]-b[i])
    print("  [%.2f,%.2f] slope=%+.4f  k_eff=%.4f"%(b[i],b[i+1],s,k))
print()
print("=== does k_eff keep rising? (asymptotic vs finite beta_c) ===")
ke=-np.diff(np.log(m))/np.diff(b)
print("  k_eff:",np.round(ke,4))
print("  increments:",np.round(np.diff(ke),4))
print("  is k_eff increasing:",bool(np.all(np.diff(ke)>0)))
print()
print("=== 2-parameter fits on the 4 largest-beta points only ===")
bb=b[3:]; mm=m[3:]
print("  points:",list(zip(np.round(bb,2),np.round(mm,6))))
for name,f,p0 in [("A exp(-k b)",lambda x,A,k:A*np.exp(-k*x),[7,1.5]),
                  ("A exp(-k b^2)",lambda x,A,k:A*np.exp(-k*x*x),[4,0.4])]:
    try:
        from scipy.optimize import curve_fit
        p,_=curve_fit(f,bb,mm,p0=p0,maxfev=40000)
        pred=f(bb,*p)
        print("  %-16s p=%s rms=%.3e"%(name,np.round(p,6),np.sqrt(np.mean((pred-mm)**2))))
    except Exception as e:
        print("  %-16s FAIL"%name)
