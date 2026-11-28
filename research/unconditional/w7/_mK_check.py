import numpy as np
from scipy.special import ive
print("EST PEAK: 0.01 GB")
print("=== CHECK: spectrum of K = otimes^N K1 with K1 = diag(t_0,t_1,t_2,...), t_j=I_{j+1}/I_1 ===")
print("    top eigenvalue = t_0^N = 1 ; second = t_1 * t_0^(N-1) = t_1")
print("    => m(K) = -ln(t_1) = ln(I_1/I_2)      (NOT 4*ln(I_1/I_2) !)")
print()
for N in (4,):
    for bt in (1.0,2.0,3.0):
        t=np.array([ive(j+1,bt)/ive(1,bt) for j in range(0,12)])
        ev=[]
        for combo in np.ndindex(*([len(t)]*N)):
            p=1.0
            for j in combo: p*=t[j]
            ev.append(p)
        ev=np.array(sorted(ev)[::-1])
        print("  N=%d beta_t=%.1f : t_0=%.10f t_1=%.10f"%(N,bt,t[0],t[1]))
        print("     top eigenvalues of K: %s"%np.round(ev[:8],10))
        mK=np.log(ev[0]/ev[1])
        print("     m(K)=ln(lam1/lam2)=%.10f   vs -ln(t_1)=%.10f   vs 4*(-ln t_1)=%.10f"%(
            mK,-np.log(t[1]),4*(-np.log(t[1]))))
    print()
print("=== so round-15 used m(K)=4*ln(I1/I2); the CORRECT value is ln(I1/I2) ===")
print()
print("=== recorrect the round-15 bound numbers (single point, range(V)=W_max=5.0311) ===")
print("%-6s %-16s %-16s %-16s %-16s"%("beta","mK correct","mK round15","beta*Wmax","bound (correct)"))
for beta in (1.0,2.0,3.0):
    t1=ive(2,beta)/ive(1,beta)
    mK=-np.log(t1)
    mK15=4*mK
    print("%-6.1f %-16.10f %-16.10f %-16.10f %-16.10f"%(beta,mK,mK15,beta*5.0311,mK-beta*5.0311))
print()
print("  (with the WRONG mK=4ln(I1/I2) I reported: beta=2 -> +3.3469-10.0622 = -6.7153)")
print("  (with the CORRECT mK=-ln t1:           beta=2 -> +0.8369-10.0622 = -9.2253)")
print("  => conclusion unchanged (vacuous for beta>~0.17), but the numbers were wrong by 4x")
