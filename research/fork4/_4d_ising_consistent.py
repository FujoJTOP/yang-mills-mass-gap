import numpy as np
print("EST PEAK: 0.5 GB")
print("="*78)
print("R229: 4D Ising -- m and tau from the SAME 2^3 layer operator (R220 mixed geometries)")
print("="*78)
print()
print("  [T] R220 used tau from a 2^4 torus (R203) and m from a 2^3 layer transfer matrix.")
print("      that MIXES geometries.  here both come from the same 2^3 layer operator:")
print("        m  = -ln(lam2/lam1)          (periodic layer)")
print("        tau = -ln(lam1^twist/lam1)   (one boundary bond flipped)")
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
                bonds.append((min(i,j),max(i,j)))
bonds=sorted(set(bonds))
print("  in-layer bonds: %d"%len(bonds))
def EL(twist):
    e=np.zeros(2**Ns,dtype=np.float64)
    for (a,b) in bonds:
        sgn=1.0
        if twist:
            # flip the bond that crosses the z boundary
            za=((bonds.index((a,b))) if False else 0)
        e+=states[:,a]*states[:,b]
    return e
# build EL with an explicit twist: flip bonds with z=0 <-> z=L-1 crossing
def ELt(twist):
    e=np.zeros(2**Ns,dtype=np.float64)
    for x in range(L):
        for y in range(L):
            for z in range(L):
                i=idx(x,y,z)
                for j in (idx((x+1)%L,y,z),idx(x,(y+1)%L,z),idx(x,y,(z+1)%L)):
                    sgn=1.0
                    if twist and z==(L-1) and j==idx(x,y,(z+1)%L):
                        sgn=-1.0
                    e+=sgn*states[:,i]*states[:,j]
    return e/2.0
print()
print("  %-8s %-16s %-16s %-16s %-16s"%("K","m_Ising","tau","m/sqrt(tau)","lam1^tw/lam1"))
for K in (0.05,0.10,0.20,0.30):
    Ep=ELt(False); Et=ELt(True)
    Tp=np.exp(K*(Ep[:,None]+Ep[None,:])+K*(states@states.T))
    Tt=np.exp(K*(Et[:,None]+Et[None,:])+K*(states@states.T))
    Tp=(Tp+Tp.T)/2; Tt=(Tt+Tt.T)/2
    wp=np.linalg.eigvalsh(Tp); wp=np.sort(wp)[::-1]
    wt=np.linalg.eigvalsh(Tt); wt=np.sort(wt)[::-1]
    m=-np.log(wp[1]/wp[0])
    tau=-np.log(abs(wt[0])/abs(wp[0]))
    print("  %-8.2f %-16.8e %-16.8e %-16.6e %-16.6f"%(K,m,tau,m/np.sqrt(tau) if tau>0 else np.nan,wt[0]/wp[0]))
print()
print("  [T] both m and tau now come from the SAME 2^3 layer operator.")
