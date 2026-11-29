import numpy as np, time
t0=time.time()
print("EST PEAK: 0.5 GB")
print("="*78)
print("R218: 3D Z2, Lx=1 slices -- the V-sum is a 1D Ising chain, so it is O(Ly)")
print("="*78)
print()
print("  [T] for Lx=1:  chi_xt = Ux(y) U'x(y)  (no V, since V^2=1)")
print("      chi_yt = Uy(y) U'y(y) V(y) V(y+1)")
print("  [T] so T(U,U') = exp(beta sum_y Ux U'x) * Tr( prod_y M(Uy U'y) ),")
print("      M(a) = [[e^{b a}, e^{-b a}],[e^{-b a}, e^{b a}]]")
print()

def build1(Ly,beta):
    S=2*Ly
    ns=1<<S
    U=((np.arange(ns)[:,None]>>np.arange(S)[None,:])&1).astype(np.int8)*2-1
    Ux=U[:,:Ly]; Uy=U[:,Ly:]
    M=[np.array([[np.exp(beta),np.exp(-beta)],[np.exp(-beta),np.exp(beta)]]),
       np.array([[np.exp(-beta),np.exp(beta)],[np.exp(beta),np.exp(-beta)]])]
    T=np.zeros((ns,ns))
    for a in range(ns):
        px=np.sum(Ux[a])
        for c in range(ns):
            A=Uy[a]*Uy[c]
            R=np.eye(2)
            for y in range(Ly):
                R=R@M[0 if A[y]>0 else 1]
            tr=np.trace(R)
            T[a,c]=np.exp(beta*np.sum(Ux[c])+beta*px)*tr
    return (T+T.T)/2

print("  %-10s %-8s %-18s %-16s"%("slice","states","gap m","m * 1 (=sigma?)"))
for Ly in (2,3,4,5):
    if time.time()-t0>190:
        print("  TIME GUARD"); break
    T=build1(Ly,1.0)
    w=np.linalg.eigvalsh(T); w=np.sort(w)[::-1]
    m=-np.log(w[1]/w[0])
    print("  %-10s %-8d %-18.8e %-16s"%("1x%d"%Ly,2*Ly,m,""))
print()
print("  [T] if m is CONSTANT in Ly, it is the length-1 wrapped string => sigma_3D(beta=1).")
print("  elapsed %.1fs"%(time.time()-t0))
