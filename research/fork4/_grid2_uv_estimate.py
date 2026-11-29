import numpy as np
from scipy.special import iv, factorial
print("EST PEAK: 0.01 GB")
print("="*78)
print("R115 (grid 2): UV single-scale estimate from K's spectrum -- t_j decay and the volume wall")
print("="*78)
print()
print("  t_j = I_{2j+1}(beta)/I_1(beta)   (SU(2) character coefficients of kappa)")
print("  large-j asymptotics: I_nu(beta) ~ (beta/2)^nu / nu!  for nu >> beta/2")
print("  => t_j ~ (beta/2)^{2j} / (2j+1)!   FACTORIAL decay")
print()
for beta in (2.0,6.0):
    print("  beta = %.1f :"%beta)
    print("    %-4s %-14s %-16s %-14s"%("j","t_j","(beta/2)^{2j}/(2j+1)!","ratio"))
    for j in (1.0,2.0,4.0,8.0):
        n=int(2*j+1)
        tj=iv(n,beta)/iv(1,beta)
        approx=(beta/2)**(2*j)/factorial(n-1)
        print("    %-4.1f %-14.3e %-16.3e %-14.6f"%(j,tj,approx,tj/approx if approx>0 else 0))
    print()
print("  === the UV truncation and the volume wall ===")
print("  a high-j sector has eigenvalue prod_l t_{j_l} <= (max t_j)^N  (N links)")
print("  but ||M_f||^2 = exp(4 beta_s N_p) , N_p = 6 L^4")
print("  condition number of T = ||M_f||^2 / lambda_1 ~ exp(4 beta_s N_p)")
print("  => need  prod t_{j_l} * exp(4 beta_s N_p) <= 1")
N=6
for L in (2,4,8):
    Np=6*L**4; bs=2.5
    print("    L=%-2d : N_p=%-8d ; 4 beta_s N_p = %-12.0f ; needed per-link suppression e^{-%.1f}"%(L,Np,4*bs*Np,4*bs*Np/N))
print()
print("  => the required j is VOLUME-DEPENDENT (j ~ N_p / N = O(L^3)).")
print("  => the UV truncation is NOT L-uniform.  [T]")
print()
print("  === what this means ===")
print("  the UV sector IS suppressed (factorially, per link); the difficulty is NOT the UV.")
print("  the obstruction is the ratio ||M_f||^2/lambda_1 = e^{O(N_p)} -- a VOLUME effect.")
print("  => the UV/IR split does not remove the volume wall; it relocates it.")
