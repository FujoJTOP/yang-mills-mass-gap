import numpy as np
print("EST PEAK: 0.001 GB")
jm6={0.5:1.3196166987,1.0:1.0962538524,1.5:0.7873149792,2.0:0.5224310339,2.5:0.3407071373,3.0:0.2376395686}
jm5={0.5:1.31960695,1.0:1.09665574,1.5:0.78895684,2.0:0.52589432,2.5:0.34528997,3.0:0.24153557}
print("=== 6-point beta_s sequence (jm=6, kv=15) ===")
print("%-8s %-16s %-16s %-14s"%("beta_s","jm=6","jm=5","jm-dec"))
for b in sorted(jm6): print("%-8.2f %-16.10f %-16.10f %-14.3e"%(b,jm6[b],jm5[b],jm6[b]-jm5[b]))
xs=np.array(sorted(jm6)); ys=np.array([jm6[b] for b in xs])
print()
print("=== slopes (still decreasing, flattening) ===")
sl=np.diff(ys)/np.diff(xs)
print("  slopes:",np.round(sl,6))
print("  |slope| monotonically decreasing =", np.all(np.abs(sl[1:])<np.abs(sl[:-1])))
print()
print("=== fits ===")
for deg in (1,2,3):
    cf=np.polyfit(xs,ys,deg); r=np.roots(cf)
    pos=[round(x.real,4) for x in r if abs(x.imag)<1e-9 and x.real>0]
    print("  deg=%d : positive roots = %s ; max|resid|=%.3e"%(deg,pos,np.max(np.abs(np.polyval(cf,xs)-ys))))
print()
print("  linear from last interval: beta_s* = %.4f"%(xs[-1]-ys[-1]/sl[-1]))
print()
print("=== ratio test: ma(beta_s)/ma(beta_s-0.5)? and log-slope ===")
for i in range(1,len(xs)):
    print("  %0.1f->%0.1f : d=%.5f  |d|/prev=%.3f"%(xs[i-1],xs[i],ys[i]-ys[i-1],abs(ys[i]-ys[i-1])/abs(ys[i-1]-ys[i-2]) if i>1 else float('nan')))
print()
print("=== exponential fit: ma = A exp(-k beta_s) ? ===")
m=ys>0
cf=np.polyfit(xs[m],np.log(ys[m]),1)
print("  ln ma = %.6f * beta_s + %.6f  => k=%.4f, A=%.4f"%(cf[0],cf[1],-cf[0],np.exp(cf[1])))
print("  (pure exponential never reaches 0 exactly; but if k>0 it decays)")
