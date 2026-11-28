import numpy as np
rng=np.random.default_rng(0)
print("EST PEAK: 0.02 GB")
print("=== TEST: does  lam2/lam1 <= tanh(Delta(B)/4)  hold? ===")
print("    A symmetric positive, v = Perron vector, B = D^-1 A D (D=diag v), B1=lam1*1")
print("    Delta_hilbert = sup_{i,j,k,l} log( B_ij B_kl / (B_il B_kj) ) ; also Delta_simple = log(maxB/minB)")
print("%-5s %-12s %-16s %-16s %-12s %-12s"%("n","lam2/lam1","Delta_hilbert","Delta_simple","tanh(Dh/4)","tanh(Ds/4)"))
bad_h=0; bad_s=0; tot=0
for trial in range(40):
    n=int(rng.integers(3,12))
    M=rng.standard_normal((n,n)); A=M@M.T/n + 0.5*np.eye(n) + 0.3
    # make symmetric positive
    A=0.5*(A+A.T)
    if np.min(A)<=0: continue
    w,V=np.linalg.eigh(A); o=np.argsort(w)[::-1]; w=w[o]; V=V[:,o]
    v=np.abs(V[:,0]); v=v/np.sum(v)     # Perron vector (positive)
    D=np.diag(v); B=np.linalg.solve(D, A@D)   # B = D^-1 A D
    # Delta_hilbert
    Dh=0.0
    for i in range(n):
        for j in range(n):
            for k in range(n):
                for l in range(n):
                    val=np.log(B[i,j]*B[k,l]/(B[i,l]*B[k,j]))
                    if val>Dh: Dh=val
    Ds=np.log(np.max(B)/np.min(B))
    r=w[1]/w[0]
    tot+=1
    if r>np.tanh(Dh/4)+1e-12: bad_h+=1
    if r>np.tanh(Ds/4)+1e-12: bad_s+=1
    if trial<12:
        print("%-5d %-12.6f %-16.6f %-16.6f %-12.6f %-12.6f"%(n,r,Dh,Ds,np.tanh(Dh/4),np.tanh(Ds/4)))
print()
print("  total valid trials: %d"%tot)
print("  VIOLATIONS:  tanh(Delta_hilbert/4): %d   tanh(Delta_simple/4): %d"%(bad_h,bad_s))
print()
print("=== also test with rescaled/ill-conditioned A ===")
bad=0; tot=0
for trial in range(40):
    n=int(rng.integers(3,10))
    M=rng.standard_normal((n,n))*np.exp(rng.standard_normal((n,n)))
    A=M@M.T; A=0.5*(A+A.T)+0.01*np.eye(n)
    if np.min(A)<=0: continue
    w,V=np.linalg.eigh(A); o=np.argsort(w)[::-1]; w=w[o]; V=V[:,o]
    v=np.abs(V[:,0]); v/=np.sum(v)
    D=np.diag(v); B=np.linalg.solve(D,A@D)
    Dh=max(np.log(B[i,j]*B[k,l]/(B[i,l]*B[k,j])) for i in range(n) for j in range(n) for k in range(n) for l in range(n))
    r=w[1]/w[0]; tot+=1
    if r>np.tanh(Dh/4)+1e-12: bad+=1
print("  ill-conditioned: total %d, violations(tanh(Delta/4)): %d"%(tot,bad))
