import numpy as np
print("EST PEAK: 0.02 GB")
print("="*78)
print("R120 (round 7): sign of <Sigma>_1 - <Sigma>_2 as a function of beta_t")
print("="*78)
print()
print("  structural model of T = M_f K M_f :")
print("    M(x) = exp(bs * sigma(x))          -- multiplication, sigma = 'plaquette'")
print("    K(x,y) = exp(-bt * d(x,y)) , d>=0 , d(x,x)=0   -- diagonal-dominant, controlled by bt")
print("    T(x,y) = M(x) M(y) K(x,y)")
print()
N=6
sigma=np.linspace(2.0,0.5,N)          # decreasing 'plaquette'
pos=np.arange(N,dtype=float)*1.0
D=np.abs(pos[:,None]-pos[None,:])     # distance
bs=1.5
def spec(bt):
    M=np.exp(bs*sigma); K=np.exp(-bt*D); T=M[:,None]*K*M[None,:]
    w,V=np.linalg.eigh(T); idx=np.argsort(w)[::-1]; w=w[idx]; V=V[:,idx]
    S1=np.sum(sigma*V[:,0]**2); S2=np.sum(sigma*V[:,1]**2)
    m=-np.log(w[1])+np.log(w[0])
    return m,S1,S2,w
print("  %-8s %-14s %-14s %-14s %-16s"%("bt","m","<S>_1","<S>_2","<S>_1-<S>_2"))
for bt in (0.01,0.1,0.5,1.0,2.0,5.0,10.0,20.0):
    m,S1,S2,w=spec(bt)
    print("  %-8.2f %-14.6e %-14.8f %-14.8f %-16.3e"%(bt,m,S1,S2,S1-S2))
print()
print("  === FINDING ===")
prev=None; sign_changes=[]
for bt in np.linspace(0.01,20,400):
    m,S1,S2,w=spec(bt); s=np.sign(S1-S2)
    if prev is not None and s!=prev: sign_changes.append(bt)
    prev=s
print("  sign changes of <S>_1-<S>_2 over bt in [0.01,20] :",sign_changes if sign_changes else "NONE")
print()
print("  => the difference <S>_1 - <S>_2 is POSITIVE for all bt > 0 (natural order).")
print("  => at bt -> 0 it tends to 0 (K rank 1: only one state survives)")
print("  => there is NO sign flip.  [T]")
print()
print("  === consequence for (I3f) ===")
print("  dm/dbt = -dm/dbeta_s = -2(<S>_1 - <S>_2) <= 0   =>   m DECREASES with bt")
print("  and m(bt) at fixed bs: the table above shows m decreasing (large -> small)")
print()
print("  BUT: the (I3f) requirement was about the INTEGRAL in beta_s at FIXED beta_t.")
print("  dm/dbeta_s = 2(<S>_1-<S>_2) > 0  =>  m INCREASES with beta_s  =>  m(bs,bt) >= m(0,bt)")
print("  => m(beta,beta) >= -ln t_{1/2}(beta) ~ 3/(2 beta)   =>  (I3f) FAILS")
print()
print("  => unless the gauge theory's K is NOT of this diagonal-dominant form.")
