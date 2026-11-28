import numpy as np
print("EST PEAK: 0.05 GB")
print("=== TEST closed form for symmetric CIRCULANT T:  tau(P) = (1/(2 lam1)) max_d sum_j |f(j+d)-f(j)| ===")
def circ_tau(f):
    N=len(f); lam1=sum(f)
    best=0.0
    for d in range(N):
        s=sum(abs(f[(j+d)%N]-f[j]) for j in range(N))
        if s>best: best=s
    return best/(2*lam1)
rng=np.random.default_rng(7)
bad=0; tot=0
for trial in range(30):
    N=int(rng.integers(5,15))
    g=rng.standard_normal(N//2+1)*np.exp(rng.standard_normal(N//2+1)*0.8)
    f=np.zeros(N)
    f[0]=abs(g[0])+0.5
    for k in range(1,N//2+1):
        if k<N-k: f[k]=abs(g[k]); f[N-k]=abs(g[k])
        elif k==N-k: f[k]=abs(g[k])
    T=np.array([[f[(i-j)%N] for j in range(N)] for i in range(N)])
    w,V=np.linalg.eigh(T); o=np.argsort(w)[::-1]; w=w[o]; V=V[:,o]
    v=np.abs(V[:,0]); 
    claimed=np.ones(N)/N
    vecok=np.allclose(v/np.linalg.norm(v), claimed/np.linalg.norm(claimed), atol=1e-8)
    vn=v/v.sum()
    D=np.diag(vn); B=np.linalg.solve(D,T@D); lam1b=B[0].sum(); P=B/lam1b
    tau_num=0.5*max(np.abs(P[i]-P[j]).sum() for i in range(N) for j in range(N))
    tau_cf=circ_tau(f)
    tot+=1
    if abs(tau_num-tau_cf)>1e-9: bad+=1
    if trial<6:
        print("  N=%-3d Perron=uniform? %-5s  tau(num)=%.12f  tau(closed form)=%.12f  diff=%.2e"%(
            N,vecok,tau_num,tau_cf,abs(tau_num-tau_cf)))
print()
print("  total %d, mismatches: %d"%(tot,bad))
print()
print("=== exponential sharpness for Gaussian / exponential kernels (circulant, large N) ===")
print("%-10s %-8s %-18s %-18s %-12s"%("kernel","xi","1-tau","1-lam2/lam1","rho"))
N=401; xs=np.arange(N)-N//2
for name,fn in (("gauss",lambda s: np.exp(-0.5*(xs/s)**2)), ("exp",lambda s: np.exp(-np.abs(xs)/s))):
    for xi in (2.0,4.0,8.0,16.0):
        f=fn(xi)
        T=np.array([[f[(i-j)%N] for j in range(N)] for i in range(N)])
        w,V=np.linalg.eigh(T); o=np.argsort(w)[::-1]; w=w[o]; V=V[:,o]
        v=np.abs(V[:,0]); v/=v.sum()
        D=np.diag(v); B=np.linalg.solve(D,T@D); lam1=B[0].sum(); P=B/lam1
        tau=0.5*max(np.abs(P[i]-P[j]).sum() for i in range(N) for j in range(N))
        r=w[1]/w[0]
        rho=(1-tau)/(1-r)
        print("%-10s %-8.1f %-18.10e %-18.10e %-12.6f"%(name,xi,1-tau,1-r,rho))
