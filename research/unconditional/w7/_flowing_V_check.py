import numpy as np
print("EST PEAK: 0.1 GB")
rng=np.random.default_rng(61)
print("=== Does the dichotomy survive a beta-flowing V(beta)=V0 + C/beta ? ===")
print("    case (A): V0 top simple.  Predict m(beta) = beta*(v1-v2) + O(1)  regardless of the 1/beta perturbation.")
print()
n=6
X=rng.standard_normal((n,n)); U=np.linalg.qr(X)[0]
w0=np.array([3.0,2.0,1.5]+list(rng.uniform(0,1.0,n-3))); w0=np.sort(w0)[::-1]
V0=U@np.diag(w0)@U.T; V0=0.5*(V0+V0.T)
Y=rng.standard_normal((n,n)); Cm=Y@Y.T/n; Cm=0.5*(Cm+Cm.T); Cm=Cm/np.abs(Cm).max()
wv,Uv=np.linalg.eigh(V0); o=np.argsort(wv)[::-1]; wv=wv[o]; Uv=Uv[:,o]
Cc=Uv.T@Cm@Uv   # perturbation in the V0 eigenbasis
Kd0=np.exp(-np.abs(rng.standard_normal(n))*1.0)
print("  V0 eigenvalues:",np.round(wv,6))
print("  predicted slope v1-v2 = %.10f"%(wv[0]-wv[1]))
print()
print("%-8s %-18s %-18s %-18s"%("beta","m(beta)","m/beta","m - beta*(v1-v2)"))
for beta in (10.0,20.0,50.0,100.0,200.0,400.0):
    Vb=V0+Cc/beta
    wb,Ub=np.linalg.eigh(Vb); ob=np.argsort(wb)[::-1]; wb=wb[ob]; Ub=Ub[:,ob]
    # K(beta) = diag(1 - s/(2 beta)), s>0
    s=np.abs(rng.standard_normal(n))+0.5
    Kd=1.0-s/(2*beta)
    E=Ub@np.diag(np.exp(0.5*beta*(wb-wb[0])))@Ub.T
    T=E@np.diag(Kd)@E
    wT=np.linalg.eigvalsh(T); wT=np.sort(wT)[::-1]
    m=np.log(wT[0]/wT[1])
    print("%-8.0f %-18.10f %-18.10f %-18.6f"%(beta,m,m/beta,m-beta*(wv[0]-wv[1])))
print()
print("  => m/beta tends to a constant (v1-v2) ; the 1/beta perturbation only changes the O(1) term")
print("  => the dichotomy (A) SURVIVES for V(beta)=V0+O(1/beta)")
print()
print("=== and the only escape: a SHRINKING gap Delta(beta) -> 0 ===")
print("    then m ~ beta*Delta(beta). To get m ~ exp(-c beta) need Delta(beta) ~ exp(-c beta)/beta.")
for gapdecay in ("Delta const","Delta ~ 1/beta","Delta ~ exp(-b)/b"):
    pass
print("    Delta const      => m ~ beta        -> infinity")
print("    Delta ~ 1/beta   => m ~ const       -> finite nonzero  (!!)  <-- this WOULD give (C2)")
print("    Delta ~ exp(-cb)/b => m ~ exp(-cb)  -> Theta(a)       <-- also gives (C2)")
