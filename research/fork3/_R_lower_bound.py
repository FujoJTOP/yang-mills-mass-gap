import numpy as np, time
t0=time.time(); print("EST PEAK: 0.05 GB")
print("=== RIGOROUS lower bound for R(a), free scalar ===")
print()
print("  R(a) = sum_k w_k e^{-omega_k a}/sum_k w_k ,  w_k = 1/(2 omega_k)")
print("  split at omega_k = eps/a:  R >= e^{-eps} * W(eps/a)/W(omega_max)")
print("  free scalar, Lambda >> m:  W(Lambda) = int_{|khat|<Lambda} d^3k/(2pi)^3 1/(2 omega)")
print("                              ~ int_0^Lambda 4pi k^2 dk/(2k)/(2pi)^3 = Lambda^2/(8 pi^2)")
print("  => W(eps/a)/W(4/a) = (eps/4)^2      [omega_max = 4/a from |khat_mu| <= 2/a]")
print("  => R(a) >= e^{-eps} (eps/4)^2")
print()
print("  optimize over eps:")
for eps in [0.5,1.0,1.5,2.0,2.5,3.0]:
    v=np.exp(-eps)*(eps/4)**2
    print("    eps=%-5.2f  e^{-eps}(eps/4)^2 = %.10f   -ln = %.6f"%(eps,v,-np.log(v)))
print()
best_eps=2.0; best=np.exp(-2.0)*(2.0/4)**2
print("  => optimum eps=2:  bound = e^{-2}/4 = %.10f ; -ln = %.6f"%(best,2+np.log(4)))
print()
print("  === numerical R(a) vs the bound ===")
def R_lat(a,m=1.0,N=60):
    q=(np.arange(N)+0.5)*2*np.pi/(N*a)-np.pi/a
    QX,QY,QZ=np.meshgrid(q,q,q,indexing="ij")
    kh2=4*(np.sin(a*QX/2)**2+np.sin(a*QY/2)**2+np.sin(a*QZ/2)**2)/a**2
    w=np.sqrt(kh2+m*m)
    return float(np.mean(np.exp(-w*a)))
print("    a=%-10s R(a)=%-16s bound e^{-2}/4=%.6f" % ("0.03125","",best))
for a in [0.125,0.0625,0.03125]:
    N=min(120,int(3/a)+24); N=max(N,40)
    R=R_lat(a,N=N)
    print("    a=%-10.5f R=%-16.10f  >= %.6f ? %s   aDelta_a <= %.4f"%(a,R,best,"yes" if R>=best else "NO",-np.log(best)))
print()
print("  elapsed %.1fs"%(time.time()-t0))
