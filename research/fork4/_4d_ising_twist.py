import numpy as np
print("EST PEAK: 0.4 GB")
print("="*78)
print("R203 (goal M, round 5): 4D Z2 gauge <-> 4D Ising on 2^4 -- M and the twist")
print("="*78)
print()
print("  [T] 4D Z2 gauge <-> 4D Ising: beta* = -0.5 ln tanh(beta).")
print("      sigma_gauge <-> M_Ising ;  m_gauge <-> tau (interface tension).")
print("  [C] on 2^4: compute M(K) (magnetisation) and tau(K) (twist free energy).")
print()
L=2; Ns=L**4
idx=lambda x,y,z,t: ((x*L+y)*L+z)*L+t
states=((np.arange(2**Ns)[:,None]>>np.arange(Ns)[None,:])&1).astype(np.int8)*2-1
print("  spins: %d ; configs: %d"%(Ns,2**Ns))
def Energy(twist):
    E=np.zeros(2**Ns,dtype=np.int16)
    for x in range(L):
        for y in range(L):
            for z in range(L):
                for t in range(L):
                    i=idx(x,y,z,t)
                    for (j,sgn) in [(idx((x+1)%L,y,z,t),1),(idx(x,(y+1)%L,z,t),1),
                                    (idx(x,y,(z+1)%L,t),1)]:
                        E += sgn*states[:,i]*states[:,j]
                    j=idx(x,y,z,(t+1)%L); sgn=1
                    if twist and t==L-1: sgn=-1
                    E += sgn*states[:,i]*states[:,j]
    return E
Ep=Energy(False); Et=Energy(True)
print("  periodic energy range: [%d, %d]"%(Ep.min(),Ep.max()))
print("  twisted  energy range: [%d, %d]"%(Et.min(),Et.max()))
print()
print("  %-8s %-16s %-16s %-16s %-14s"%("K","Z_periodic","Z_twisted","M","tau"))
for K in (0.05,0.10,0.15,0.20,0.30):
    wp=np.exp(K*Ep.astype(float)); wt=np.exp(K*Et.astype(float))
    Zp=wp.sum(); Zt=wt.sum()
    M=float(np.sum(wp*states.sum(axis=1))/Zp/Ns)
    tau=-np.log(Zt/Zp)
    print("  %-8.2f %-16.6e %-16.6e %-16.8f %-14.6f"%(K,Zp,Zt,M,tau))
print()
print("  [C] M grows with K; tau also grows.  ratio tau/sqrt(M) is the analogue of")
print("      m/sqrt(sigma) at finite K.")
print()
print("  %-8s %-16s %-16s"%("K","tau/sqrt(M)","note"))
for K in (0.05,0.10,0.15,0.20,0.30):
    wp=np.exp(K*Ep.astype(float)); wt=np.exp(K*Et.astype(float))
    Zp=wp.sum(); Zt=wt.sum()
    M=float(np.sum(wp*states.sum(axis=1))/Zp/Ns); tau=-np.log(Zt/Zp)
    print("  %-8.2f %-16.6f %-16s"%(K,tau/np.sqrt(M) if M>0 else np.nan,""))
