import numpy as np
print("EST PEAK: 0.1 GB")
print("="*78)
print("R179b (round 4): 4D Ising on 2^4 -- is M nonzero exactly below K_c ?")
print("="*78)
bc=0.5*np.log(1+np.sqrt(2))
Kc=np.log(1/np.tanh(bc))/2
print("  [T] beta_c = 0.5 ln(1+sqrt2) = %.10f"%bc)
print("  [T] tanh(beta_c) = sqrt2 - 1 = %.10f"%(np.sqrt(2)-1))
print("  [C] dual Ising coupling at beta_c : K_c = %.10f"%Kc)
print()
L=2; Ns=L**4
states=np.array([[1 if (m>>i)&1 else -1 for i in range(Ns)] for m in range(2**Ns)],dtype=float)
idx=lambda x,y,z,t: ((x*L+y)*L+z)*L+t
bset=set()
for x in range(L):
    for y in range(L):
        for z in range(L):
            for t in range(L):
                i=idx(x,y,z,t)
                for j in (idx((x+1)%L,y,z,t),idx(x,(y+1)%L,z,t),idx(x,y,(z+1)%L,t),idx(x,y,z,(t+1)%L)):
                    bset.add((min(i,j),max(i,j)))
bonds=sorted(bset)
print("  distinct bonds on the 2^4 torus: %d"%len(bonds))
E=np.array([sum(s[a]*s[b] for a,b in bonds) for s in states])
R=states.sum(axis=1)
def M_of(K,h):
    w=np.exp(K*E+h*R); Z=w.sum(); p=w/Z
    return float(np.sum(p*R)/Ns)
print()
print("  %-8s %-6s %-16s %-10s"%("K","side","M per spin","verdict"))
row=[]
for K in (0.05,0.10,0.15,0.20,0.30,0.40):
    m=M_of(K,1e-3)
    side="K<Kc" if K<Kc else "K>Kc"
    print("  %-8.3f %-6s %-16.8f %-10s"%(K,side,m,"ordered" if m>0.05 else "disordered"))
    row.append((K,m))
print()
print("  === does M vanish above K_c and stay positive below ? (data-driven) ===")
below=[r for r in row if r[0]<Kc]; above=[r for r in row if r[0]>Kc]
print("  max M below K_c = %.6f ; max M above K_c = %.6f"%(max(x[1] for x in below),max(x[1] for x in above)))
print()
print("  NOTE: 2^4 is a tiny lattice -- finite-size rounding of the transition is expected.")
print("  the [T] content is the SELF-DUAL POINT (closed form); the numerics is [C].")
