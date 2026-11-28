import numpy as np
print("EST PEAK: 0.1 GB")
rng=np.random.default_rng(21)
print("=== Is m(beta)=ln(lam1/lam2) of T(beta)=e^{bV/2} K e^{bV/2} monotone in b ? ===")
print("    (V symmetric, K diagonal positive) -- random test")
print()
print("%-5s %-6s %-10s %-10s %-10s %-10s %-10s %-8s"%("n","trial","b=0.5","b=1","b=2","b=3","b=4","mono-dec?"))
nonmono=0; tot=0
for trial in range(15):
    n=int(rng.integers(4,9))
    X=rng.standard_normal((n,n)); V=0.5*(X+X.T)
    Kd=np.exp(-rng.random(n)*3.0)          # decay like t_j
    K=np.diag(Kd)
    def mat(b):
        M=np.real(np.linalg.matrix_power if False else 0)  # placeholder
        # e^{bV/2} via eigendecomposition
        w,U=np.linalg.eigh(V)
        E=U@np.diag(np.exp(0.5*b*w))@U.T
        return E@K@E
    ms=[]
    for b in (0.5,1.0,2.0,3.0,4.0):
        T=mat(b)
        w=np.linalg.eigvalsh(T); w=np.sort(w)[::-1]
        if w[1]<=0: ms.append(float('nan')); continue
        ms.append(np.log(w[0]/w[1]))
    dec=all(ms[i+1]<=ms[i]+1e-12 for i in range(len(ms)-1))
    tot+=1
    if not dec: nonmono+=1
    if trial<10:
        print("%-5d %-6d %-10.5f %-10.5f %-10.5f %-10.5f %-10.5f %-8s"%(n,trial,ms[0],ms[1],ms[2],ms[3],ms[4],dec))
print()
print("  total %d, NOT monotone decreasing: %d"%(tot,nonmono))
print()
print("=== also test with V having a SMALL top gap (like the toy model: Wmax-gap ~ 0.01) ===")
nonmono=0; tot=0
for trial in range(15):
    n=10
    w=np.array([5.0311,5.0208,5.0120]+list(rng.uniform(0.5,4.5,n-3)))
    w=np.sort(w)[::-1]
    X=rng.standard_normal((n,n)); U=np.linalg.qr(X)[0]
    V=U@np.diag(w)@U.T; V=0.5*(V+V.T)
    Kd=np.exp(-rng.random(n)*3.0); K=np.diag(Kd)
    wv,Uv=np.linalg.eigh(V)
    def mat(b):
        E=Uv@np.diag(np.exp(0.5*b*wv))@Uv.T
        return E@K@E
    ms=[]
    for b in (0.5,1.0,2.0,3.0,4.0,5.0,6.0):
        T=mat(b); ww=np.linalg.eigvalsh(T); ww=np.sort(ww)[::-1]
        ms.append(np.log(ww[0]/ww[1]) if ww[1]>0 else float('nan'))
    dec=all(ms[i+1]<=ms[i]+1e-12 for i in range(len(ms)-1))
    tot+=1
    if not dec: nonmono+=1
    if trial<6: print("  trial %d: m = %s  mono-dec=%s"%(trial,np.round(ms,5),dec))
print()
print("  total %d, NOT monotone decreasing: %d"%(tot,nonmono))
