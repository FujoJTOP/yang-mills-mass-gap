import numpy as np
print("EST PEAK: 0.05 GB")
print("=== CORRECTED: proper periodic kernels, circulant T, closed-form tau ===")
print("    tau(P) = (1/(2 lam1)) max_d sum_j |f((j+d)%N)-f(j)| ,  lam1=sum f")
def circ_tau(f):
    N=len(f); lam1=float(np.sum(f)); 
    best=max(float(np.sum(np.abs(np.roll(f,d)-f))) for d in range(N))
    return best/(2*lam1)
print()
print("%-10s %-8s %-8s %-18s %-18s %-10s"%("kernel","xi","lam1","1-tau","1-lam2/lam1","rho"))
N=401
for name,g in (("gauss", lambda d,s: np.exp(-0.5*(d/s)**2)),
               ("exp",   lambda d,s: np.exp(-np.abs(d)/s)),
               ("laplace2",lambda d,s: 1.0/(1.0+(d/s)**2))):
    for xi in (2.0,4.0,8.0,16.0,32.0):
        d=np.minimum(np.arange(N), N-np.arange(N)).astype(float)
        f=g(d,xi)
        T=np.array([[f[(i-j)%N] for j in range(N)] for i in range(N)])
        w,V=np.linalg.eigh(T); o=np.argsort(w)[::-1]; w=w[o]; V=V[:,o]
        v=np.abs(V[:,0]); unif=np.allclose(v/np.linalg.norm(v), np.ones(N)/np.sqrt(N), atol=1e-7)
        lam1=float(np.sum(f))
        tau_cf=circ_tau(f)
        r=w[1]/w[0]
        rho=(1-tau_cf)/(1-r)
        print("%-10s %-8.1f %-8.3f %-18.10e %-18.10e %-10.6f  unif=%s"%(name,xi,lam1,1-tau_cf,1-r,rho,unif))
    print()
print("=== also: 2D Ising again but with the CORRECT definition check (non-circulant, so formula does NOT apply) ===")
print("    (already verified in TAU-EXPONENTIAL-SHARPNESS.md : 18/18 bound holds, rho in [0.52,0.94])")
