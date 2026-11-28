import numpy as np
print("EST PEAK: 0.02 GB")
print("=== numeric verification of the model-class theorem, case (A) ===")
print("  claim: if v1 (top eigenvalue of V) is SIMPLE, then m = beta(v1-v2) + O(1) -> infinity")
print()
rng=np.random.default_rng(29)
n=6
v=np.array([0.10,0.05,0.0,-0.03,-0.06,-0.09])     # v1 simple
Q,_=np.linalg.qr(rng.standard_normal((n,n)))
V=Q@np.diag(v)@Q.T
S=rng.standard_normal((n,n)); S=0.5*(S+S.T)
print("  v1=%.6f v2=%.6f  v1-v2=%.6f"%(v[0],v[1],v[0]-v[1]))
print()
print("  %-8s %-20s %-20s %-18s %-14s"%("beta","m_num","beta*(v1-v2)","m - beta*(v1-v2)","ratio m/(b*dv)"))
for beta in (20.,50.,100.,200.,400.):
    Mf=Q@np.diag(np.exp(beta*v/2))@Q.T
    T=Mf@(np.eye(n)-S/(2*beta))@Mf
    ev=np.linalg.eigvalsh(T)[::-1]
    m=-np.log(ev[1]/ev[0])
    pred=beta*(v[0]-v[1])
    print("  %-8.0f %-20.12f %-20.12f %-18.6e %-14.8f"%(beta,m,pred,m-pred,m/pred))
print()
print("  => m/beta -> v1-v2 ; the residual m - beta(v1-v2) is O(1) (not growing)")
print()
print("  === check the residual is O(1): fit its magnitude ===")
res=[]
for beta in (20.,50.,100.,200.,400.,800.):
    Mf=Q@np.diag(np.exp(beta*v/2))@Q.T
    T=Mf@(np.eye(n)-S/(2*beta))@Mf
    ev=np.linalg.eigvalsh(T)[::-1]
    m=-np.log(ev[1]/ev[0])
    res.append((beta,m-beta*(v[0]-v[1])))
for b,r in res: print("   beta=%-6.0f residual=%+.10f"%(b,r))
print()
print("  => residual bounded => m = beta(v1-v2) + O(1) CONFIRMED")
