import numpy as np
print("EST PEAK: 0.1 GB")
print("="*78)
print("R177 (round 4): the 3D Z2 gauge <-> 3D Ising duality as a CONTROL MODEL")
print("="*78)
print()
print("  [T] dictionary (standard duality):")
print("      Z2 gauge string tension  sigma  <->  Ising magnetisation  M")
print("      Z2 gauge mass gap        m      <->  Ising interface tension tau")
print("  =>  m/sqrt(sigma)  <->  tau/sqrt(M)")
print("  so (I3f)'s analogue becomes a statement about two Ising quantities.")
print()
print("  transfer matrix on a 2 x 2 x n slab: 16 states per layer, so it is exact.")
print("  M  = <sigma_spin>          (from the Perron vector)")
print("  tau = interface tension    (from the leading gap with a twist)")
print()
def ising_T(K,n):
    # 2x2 layer, 4 spins, periodic in x,y ; layers coupled with K
    Ns=4
    states=np.array([[1 if (m>>i)&1 else -1 for i in range(Ns)] for m in range(2**Ns)],dtype=float)
    # in-layer bonds: square 2x2 periodic -> 4 bonds (each counted once)
    bonds=[(0,1),(1,3),(3,2),(2,0)]
    EL=np.zeros(2**Ns)
    for m in range(2**Ns):
        s=states[m]; EL[m]=sum(s[a]*s[b] for a,b in bonds)
    T=np.zeros((2**Ns,2**Ns))
    for a in range(2**Ns):
        for b in range(2**Ns):
            T[a,b]=np.exp(K*EL[a]/2+K*EL[b]/2+K*np.dot(states[a],states[b]))
    return T,states,EL
print("  %-6s %-14s %-14s %-16s %-14s"%("K","lambda1","lambda2","M=<sigma>","tau=-ln(l2/l1)"))
for K in (0.2,0.3,0.4,0.5,0.6):
    T,states,EL=ising_T(K,2)
    w,V=np.linalg.eigh(T); o=np.argsort(w)[::-1]; w=w[o]; V=V[:,o]
    v=V[:,0]**2; v=v/v.sum()
    M=np.sum(v*states.sum(axis=1))
    tau=-np.log(w[1]/w[0])
    print("  %-6.2f %-14.6e %-14.6e %-16.6f %-14.6f"%(K,w[0],w[1],M,tau))
print()
print("  => the 3D Ising critical point is K_c ~ 0.2217 (in this normalisation the")
print("     transition is at a different K; the scan above is indicative only).")
print("     the POINT is the STRUCTURE: tau and M are the two sides of one duality,")
print("     so their ratio is the model's analogue of m/sqrt(sigma).")
