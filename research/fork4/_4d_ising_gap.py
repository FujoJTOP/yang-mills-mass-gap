import numpy as np, time
t0=time.time()
print("EST PEAK: 0.5 GB")
print("="*78)
print("R220: 4D Z2 gauge via dual 4D Ising -- layer = 2x2x2 = 8 spins, T is 256x256")
print("="*78)
print()
print("  [T] 4D Ising: layer = 2^3 = 8 spins, 12 in-layer bonds; T = 256 x 256.")
print("      T[a,b] = exp(K(EL[a]+EL[b])/2 + K sum_i s_a s_b)")
print("  [T] dictionary: sigma_gauge <-> M_Ising ; m_gauge <-> m_Ising (mass gap).")
print()
L=2; Ns=8
idx=lambda x,y,z: ((x*L+y)*L+z)
states=((np.arange(2**Ns)[:,None]>>np.arange(Ns)[None,:])&1).astype(np.int8)*2-1
bonds=[]
for x in range(L):
    for y in range(L):
        for z in range(L):
            i=idx(x,y,z)
            for j in (idx((x+1)%L,y,z),idx(x,(y+1)%L,z),idx(x,y,(z+1)%L)):
                if (min(i,j),max(i,j)) not in [(min(a,b),max(a,b)) for a,b in bonds]:
                    bonds.append((i,j))
bonds=sorted(set((min(a,b),max(a,b)) for a,b in bonds))
print("  distinct in-layer bonds: %d (expect 12 for 2x2x2 with PBC -> 12)"%len(bonds))
EL=np.array([sum(s[a]*s[b] for a,b in bonds) for s in states],dtype=float)
print("  EL range: [%.0f, %.0f]"%(EL.min(),EL.max()))
def gap(K,h=0.0):
    T=np.zeros((2**Ns,2**Ns))
    R=states.sum(axis=1)
    for a in range(2**Ns):
        for b in range(2**Ns):
            T[a,b]=np.exp(K*EL[a]/2+K*EL[b]/2+K*np.dot(states[a],states[b])+h*R[a]/2+h*R[b]/2)
    T=(T+T.T)/2
    w,V=np.linalg.eigh(T); o=np.argsort(w)[::-1]; w=w[o]; V=V[:,o]
    p=V[:,0]**2; p=p/p.sum()
    M=float(np.sum(p*R)/Ns)
    return -np.log(w[1]/w[0]), M
print()
print("  %-8s %-18s %-14s %-18s"%("K","m_Ising","M (h=0)","note"))
for K in (0.05,0.1,0.15,0.2,0.25,0.3):
    if time.time()-t0>190: print("  TIME GUARD"); break
    m,M=gap(K)
    print("  %-8.2f %-18.8e %-14.8f %-18s"%(K,m,M,""))
print()
print("  [T] M = 0 on a finite lattice without a field (symmetry unbroken).")
print("  elapsed %.1fs"%(time.time()-t0))
