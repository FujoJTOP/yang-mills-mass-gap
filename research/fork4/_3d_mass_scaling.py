import numpy as np
print("EST PEAK: 0.2 GB")
print("="*78)
print("R209: 3D Z2 gauge via the dual 3D Ising mass gap -- K-scaling")
print("="*78)
print()
print("  [T] 3D Z2 gauge <-> 3D Ising.  the gauge beta -> inf maps to K = beta* -> 0.")
print("  [T] so the gauge mass at weak coupling = the dual Ising mass gap at small K.")
print("      if m_Ising(K) ~ c K, then m_gauge ~ c exp(-2 beta) (since K ~ exp(-2 beta)).")
print()
Ns=4
states=np.array([[1 if (m>>i)&1 else -1 for i in range(Ns)] for m in range(2**Ns)],dtype=float)
bonds=[(0,1),(1,3),(3,2),(2,0)]
EL=np.array([sum(s[a]*s[b] for a,b in bonds) for s in states])
def build(K):
    T=np.zeros((2**Ns,2**Ns))
    for a in range(2**Ns):
        for b in range(2**Ns):
            T[a,b]=np.exp(K*EL[a]/2+K*EL[b]/2+K*np.dot(states[a],states[b]))
    return (T+T.T)/2
print("  %-10s %-16s %-16s %-16s"%("K","m_Ising","m/K","-ln K"))
prev=None
for K in (0.05,0.1,0.2,0.3,0.4,0.5,0.7,1.0):
    T=build(K)
    w=np.linalg.eigvalsh(T); w=np.sort(w)[::-1]
    m=-np.log(w[1]/w[0])
    print("  %-10.2f %-16.8e %-16.8f %-16.4f"%(K,m,m/K,-np.log(K)))
print()
print("  => if m/K is roughly CONSTANT, then m_Ising ~ cK and m_gauge ~ c exp(-2 beta).")
print()
print("  [T] with sigma <-> M_Ising ~ 3K ~ exp(-2 beta), we get sqrt(sigma) ~ exp(-beta),")
print("      hence m_gauge / sqrt(sigma) ~ exp(-beta) -> 0.")
print("  [T] this is consistent with R201's [C] result sqrt(beta*) ~ exp(-beta).")
