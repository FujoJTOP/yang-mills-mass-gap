import numpy as np
from scipy.special import iv
print("EST PEAK: 0.05 GB")
print("=== VERIFY: does the PROJECT t_j = I_{j+1}/I_1 go to 0 (compact) or 1 (non-compact)? ===")
for beta in (0.5,2.0,5.0,10.0):
    row=[iv(j+1,beta)/iv(1,beta) for j in (0,1,2,5,10,20,50,100)]
    print("  beta=%-5.1f  I_{j+1}/I_1  j=0,1,2,5,10,20,50,100 :"%beta)
    print("           ",["%.3e"%v for v in row])
print()
print("=== and SU(2) t_hat_j = 2 I_{2j+1}/beta_t (physical spin j) ===")
for beta in (0.5,2.0,5.0,10.0):
    row=[2*iv(2*j+1,beta)/beta for j in (0,0.5,1,2,5,10,25,50)]
    print("  beta=%-5.1f : "%beta,["%.3e"%v for v in row])
print()
print("=== fork2's identity:  t_hat_j = c * t_j^proj  with c = 2 I_1(beta)/beta ? ===")
for beta in (0.5,2.0,5.0):
    c=2*iv(1,beta)/beta
    lhs=[2*iv(j+1,beta)/beta for j in (0,1,2,3)]
    rhs=[c*(iv(j+1,beta)/iv(1,beta)) for j in (0,1,2,3)]
    print("  beta=%-5.1f  c=%.10f  max|lhs-rhs|=%.3e"%(beta,c,max(abs(a-b) for a,b in zip(lhs,rhs))))
print()
print("=== CONCLUSION CHECK ===")
print("  project t_j -> 0 ?", all(iv(j+1,2.0)/iv(1,2.0) < 1e-3 for j in (20,50,100)))
print("  => project model K IS compact (all t_j -> 0).")
print("  => my ROUND332 claim 'project t_j -> 1, non-compact' is WRONG.")
