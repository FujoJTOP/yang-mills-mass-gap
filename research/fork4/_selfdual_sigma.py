import numpy as np
from scipy.optimize import brentq
print("EST PEAK: 0.05 GB")
print("="*78)
print("R179 (round 4 of (Isigma)): self-dual point of 4D Z2 gauge theory")
print("="*78)
print()
print("  [T] 4D Z2 gauge theory is self-dual:  tanh(beta*) = exp(-2 beta).")
print("  [T] the phase transition sits at the self-dual point beta_c = beta*_c, i.e.")
print("      tanh(beta_c) = exp(-2 beta_c).")
f=lambda b: np.tanh(b)-np.exp(-2*b)
bc=brentq(f,0.1,2.0)
print("  [T] => beta_c = %.10f"%bc)
print("      check: tanh(beta_c)=%.10f  exp(-2 beta_c)=%.10f  diff=%.2e"%(np.tanh(bc),np.exp(-2*bc),np.tanh(bc)-np.exp(-2*bc)))
print()
print("  [T] duality dictionary for the loop observables:")
print("      Wilson loop area-law coeff sigma(beta)  <->  't Hooft loop coeff at beta*")
print("      => sigma(beta) is an ORDER PARAMETER of the dual (4D Ising) model.")
print("      => sigma > 0 iff beta < beta_c (confining phase), sigma = 0 iff beta > beta_c.")
print()
print("  === exact 4D Ising on 2^4 = 16 spins (65536 configs) ===")
L=2; Ns=L**4
print("  sites: %d ; configurations: %d"%(Ns,2**Ns))
states=np.array([[1 if (m>>i)&1 else -1 for i in range(Ns)] for m in range(2**Ns)],dtype=float)
# periodic bonds in 4 directions on a 2^4 torus
bonds=[]
idx=lambda x,y,z,t: ((x*L+y)*L+z)*L+t
for x in range(L):
    for y in range(L):
        for z in range(L):
            for t in range(L):
                i=idx(x,y,z,t)
                bonds.append((i,idx((x+1)%L,y,z,t)))
                bonds.append((i,idx(x,(y+1)%L,z,t)))
                bonds.append((i,idx(x,y,(z+1)%L,t)))
                bonds.append((i,idx(x,y,z,(t+1)%L)))
bonds=bonds[:len(bonds)//1]
# each bond counted twice (i->j and j->i) ; keep unique
bset=set()
for (a,b) in bonds: bset.add((min(a,b),max(a,b)))
bonds=sorted(bset)
print("  distinct bonds: %d (expect 4*2^4/1 = 64? check)"%len(bonds))
E=np.array([sum(s[a]*s[b] for a,b in bonds) for s in states])
print("  energy range: [%d, %d]"%(E.min(),E.max()))
def M_of(K,h):
    w=np.exp(K*E+h*states.sum(axis=1))
    Z=w.sum()
    p=w/Z
    return float(np.sum(p*states.sum(axis=1))/Ns)
print()
print("  %-8s %-16s %-16s"%("K","M (h=1e-4)","M/Ns per spin"))
print("  [T] K_c in the Ising normalisation = beta*_c = %.6f"%np.log(1/np.tanh(bc))/2)
Kc=np.log(1/np.tanh(bc))/2
for K in (0.05,0.10,0.15,0.20,0.25,0.30):
    m=M_of(K,1e-4)
    print("  %-8.2f %-16.8f %-16.8f %s"%(K,m,m,"< K_c" if K<Kc else "> K_c"))
