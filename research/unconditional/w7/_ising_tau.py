import numpy as np
print("EST PEAK: 0.01 GB")
print("=== validations on exactly-solvable reflection-positive models ===")
print()
print("--- 1D Ising transfer matrix T=[[e^b,e^-b],[e^-b,e^b]] : exact lam2/lam1 = tanh(b) ---")
print("%-8s %-14s %-14s %-14s %-14s %-8s"%("beta","lam2/lam1","tau","2*tau","tau>=r?","2tau>=r?"))
for beta in (0.1,0.5,1.0,2.0,3.0,5.0):
    T=np.array([[np.exp(beta),np.exp(-beta)],[np.exp(-beta),np.exp(beta)]])
    w,V=np.linalg.eigh(T); o=np.argsort(w)[::-1]; w=w[o]; V=V[:,o]
    v=np.abs(V[:,0]); v/=v.sum()
    B=np.linalg.solve(np.diag(v), T@np.diag(v))
    lam1=B[0].sum(); P=B/lam1
    tau=0.5*max(np.abs(P[i]-P[j]).sum() for i in range(2) for j in range(2))
    r=w[1]/w[0]
    print("%-8.2f %-14.10f %-14.10f %-14.10f %-8s %-8s"%(beta,r,tau,2*tau,"OK" if r<=tau+1e-12 else "V","OK" if r<=2*tau+1e-12 else "V"))
print("  exact tanh(beta):",[round(float(np.tanh(b)),10) for b in (0.1,0.5,1.0,2.0,3.0,5.0)])
print()
print("--- 1D quantum XY / free-fermion chain via 2x2 block transfer: gap ratio vs tau ---")
print("    (use a 2-site transfer matrix built from Ising blocks: T2 = T^2 -> check tau(P^2) >= lam2^2/lam1^2)")
for beta in (0.5,1.0,2.0,4.0):
    T=np.array([[np.exp(beta),np.exp(-beta)],[np.exp(-beta),np.exp(beta)]])
    w_a,V_a=np.linalg.eigh(T); r_a=w_a[0]/w_a[1] if w_a[0]<w_a[1] else w_a[1]/w_a[0]
    v=np.ones(2)/2; B=np.linalg.solve(np.diag(v),T@np.diag(v)); lam1=B[0].sum(); P=B/lam1
    tau1=0.5*max(np.abs(P[i]-P[j]).sum() for i in range(2) for j in range(2))
    T2=T@T; w2,V2=np.linalg.eigh(T2); o=np.argsort(w2)[::-1]; w2=w2[o]; V2=V2[:,o]
    v2=np.abs(V2[:,0]); v2/=v2.sum(); B2=np.linalg.solve(np.diag(v2),T2@np.diag(v2)); lam21=B2[0].sum(); P2=B2/lam21
    tau2_=0.5*max(np.abs(P2[i]-P2[j]).sum() for i in range(2) for j in range(2))
    r2=w2[1]/w2[0]
    print("  beta=%-4.1f : lam2^2/lam1^2=%.8f   tau(P^2)=%.8f  tau(P)^2=%.8f  2*tau(P^2)=%.8f"%(
        beta, r2, tau2_, tau1**2, 2*tau2_))
print()
print("=== CONCLUSION CHECK: is  lam2/lam1 <= 2*tau  consistent with exact tanh(beta)? ===")
for beta in (0.1,1.0,3.0,5.0):
    T=np.array([[np.exp(beta),np.exp(-beta)],[np.exp(-beta),np.exp(beta)]])
    w,V=np.linalg.eigh(T); v=np.abs(V[:,np.argmax(w)]); v/=v.sum()
    B=np.linalg.solve(np.diag(v), T@np.diag(v)); lam1=B[0].sum(); P=B/lam1
    tau=0.5*max(np.abs(P[i]-P[j]).sum() for i in range(2) for j in range(2))
    print("  beta=%-4.1f : tanh=%.10f  tau=%.10f  2*tau=%.10f  margin(2tau - r)=%.3e"%(beta,np.tanh(beta),tau,2*tau,2*tau-np.tanh(beta)))
