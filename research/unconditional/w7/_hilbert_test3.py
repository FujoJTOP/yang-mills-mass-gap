import numpy as np
rng=np.random.default_rng(2)
print("EST PEAK: 0.02 GB")
print("=== rigorous check: which of  tau, 2*tau  bounds lam2 rigorously? ===")
nt=0; n2t=0; nv=0; tot=0
ratios=[]
for trial in range(400):
    n=int(rng.integers(3,9))
    X=rng.standard_normal((n,n))*1.5
    A=np.exp(0.5*(X+X.T)); A=np.maximum(A,1e-14)
    w,V=np.linalg.eigh(A); o=np.argsort(w)[::-1]; w=w[o]; V=V[:,o]
    v=np.abs(V[:,0]); v/=np.sum(v)
    D=np.diag(v); B=np.linalg.solve(D,A@D)
    lam1=B[0].sum(); P=B/lam1
    tau=0.5*max(np.abs(P[i]-P[j]).sum() for i in range(n) for j in range(n))
    r=w[1]/w[0]; tot+=1
    ratios.append(r/max(tau,1e-30))
    if r>tau+1e-10: nt+=1
    if r>2*tau+1e-10: n2t+=1
print("  trials=%d"%tot)
print("  violations of lam2<=tau   : %d"%nt)
print("  violations of lam2<=2*tau : %d"%n2t)
print("  lam2/tau : min=%.4f median=%.4f max=%.4f"%(min(ratios),float(np.median(ratios)),max(ratios)))
print()
print("=== so which is the provable bound? test the sup-norm argument directly ===")
print("  claim A: ||P x||_inf <= 2*tau*||x||_inf  on {sum pi x = 0}")
print("  claim B: ||P x||_inf <= tau*||x||_inf    on {sum pi x = 0}")
violA=0; violB=0; trials=0
for trial in range(200):
    n=int(rng.integers(3,9))
    X=rng.standard_normal((n,n))*1.5
    A=np.exp(0.5*(X+X.T)); P=A/A.sum(axis=1,keepdims=True)
    # stationary pi: left eigenvector of P with eigenvalue 1
    wl,Vl=np.linalg.eig(P.T); i=np.argmin(np.abs(wl-1)); pi=np.real(Vl[:,i]); pi/=pi.sum()
    tau=0.5*max(np.abs(P[i,:]-P[j,:]).sum() for i in range(n) for j in range(n))
    # random x with sum pi x = 0, normalized
    for _ in range(30):
        x=rng.standard_normal(n); x-= (pi@x)*np.ones(n)   # NOT exactly pi-orthogonal; do proper proj
        x-= (pi@x)/np.sum(pi*np.ones(n))*np.ones(n)
        x-= (pi@x)*np.ones(n)/np.sum(pi*np.ones(n))
        # proper: enforce sum pi x = 0
        x -= (pi@x)*np.ones(n)   # gives sum pi x = sum pi x - (pi.x)*sum pi = 0
        nrm=np.max(np.abs(x))
        if nrm<1e-12: continue
        x/=nrm
        y=P@x
        if np.max(np.abs(y))>2*tau+1e-9: violA+=1
        if np.max(np.abs(y))>tau+1e-9: violB+=1
        trials+=1
print("  trials=%d : violations of ||Px||<=2tau : %d ; of ||Px||<=tau : %d"%(trials,violA,violB))
