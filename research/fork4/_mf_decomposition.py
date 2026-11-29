import numpy as np
from scipy.linalg import logm
print("EST PEAK: 0.01 GB")
print("="*78)
print("R112 (54th line): is  -ln(M_f K M_f) = -2 ln M_f - ln K ?")
print("="*78)
rng=np.random.default_rng(53)
n=6
A=np.abs(rng.uniform(-1,1,(n,n)))+0.5*np.eye(n)
A=A@A.T+0.5*np.eye(n)
Kp=np.abs(rng.uniform(-1,1,(n,n)))+0.5*np.eye(n)
Kp=Kp@Kp.T+0.5*np.eye(n)
T=A@Kp@A
print()
print("  ||[A,K]||        = %.6f   (generically nonzero)"%np.linalg.norm(A@Kp-Kp@A))
lhs=-logm(T).real
rhs=-2*logm(A).real-logm(Kp).real
print("  || -ln(T) - (-2 ln A - ln K) || = %.6f"%np.linalg.norm(lhs-rhs))
print("  => the decomposition H_eff = V + K_eff is NOT an operator identity. [T]")
print()
print("=== the valid operator bound ===")
lmaxA=np.linalg.eigvalsh(A).max()
l2T=np.sort(np.linalg.eigvalsh(T))[-2]
l2K=np.sort(np.linalg.eigvalsh(Kp))[-2]
print("  M_f K M_f <= ||M_f||^2 K   =>  lambda_2(T) <= ||M_f||^2 lambda_2(K)")
print("  numeric: lambda_2(T)=%.6e ; ||M_f||^2 lambda_2(K)=%.6e ; holds? %s"%(l2T,lmaxA**2*l2K,l2T<=lmaxA**2*l2K+1e-10))
print()
print("  in the lattice: ||M_f|| = exp(2 beta_s N_p) , N_p = 6L^4 plaquettes")
print("  => m >= m_K - 4 beta_s N_p")
for L in (2,4,8):
    Np=6*L**4
    print("     L=%-2d : N_p=%-7d ; 4 beta_s N_p = %-14.1f (beta_s=2.5)"%(L,Np,4*2.5*Np))
print("  => the only valid decomposition gives a VACUOUS (negative) bound. [NG] for the 54th line.")
