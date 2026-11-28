import numpy as np
from scipy.special import ive
print("EST PEAK: 0.05 GB")
# SU(2): chi_j(g) = sin((2j+1)theta)/sin(theta),  tr(g) = 2 cos(theta)
# claim:  e^{beta tr(g)/2} = sum_{j=0,1/2,1,...} (2j+1) * (2 I_{2j+1}(beta)/beta) * chi_j(g)
def chi(j,t):
    a=(2*j+1)*t; s=np.sin(t)
    return np.where(np.abs(s)>1e-14, np.sin(a)/np.where(np.abs(s)>1e-14,s,1.0), 2*j+1.0)
th=np.linspace(0.02,np.pi-0.02,401)
print("=== verify  sum_j (2j+1)(2 I_{2j+1}(b)/b) chi_j  =  exp(b cos(theta)) ===")
for beta in (0.5,1.0,2.0,5.0,10.0):
    lhs=np.exp(beta*np.cos(th))
    rhs=np.zeros_like(th)
    for jj in range(0,80):
        j=jj/2.0
        if j==0:
            c=2*ive(1,beta)/beta          # I_0 scaled: ive(1,b)=I_1? careful
        c=2.0*ive(2*jj+1,beta)/beta
        rhs+= (2*j+1)*c*chi(j,th)
    print("  beta=%-5.1f  max|rhs-lhs|=%.3e   rel=%.3e"%(beta,np.abs(rhs-lhs).max(),np.abs(rhs-lhs).max()/np.abs(lhs).max()))
print()
print("=== NOTE: scipy ive(v,z) = I_v(z)*exp(-|z|). Ratios ive(v)/ive(1) = I_v/I_1. OK. ===")
print("=== coefficients c_j = 2*I_{2j+1}(b)/b : sign check ===")
for beta in (0.5,2.0,10.0):
    cs=[2.0*ive(2*jj+1,beta)/beta for jj in range(0,6)]
    print("  beta=%-5.1f c_j (j=0,1/2,...,5/2) = %s  all>0? %s"%(beta,np.round(cs,8),all(c>0 for c in cs)))
print()
print("=== the model's t_j = I_{j+1}/I_1 is a DIFFERENT convention (integer j) ===")
for beta in (2.0,):
    mine=[ive(j+1,beta)/ive(1,beta) for j in range(0,6)]
    su2 =[2.0*ive(2*j+1,beta)/beta for j in range(0,6)]
    print("  beta=%.1f  model t_j  = %s"%(beta,np.round(mine,8)))
    print("  beta=%.1f  SU(2) c_j  = %s"%(beta,np.round(su2,8)))
