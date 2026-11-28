import numpy as np
from scipy.special import ive
print("EST PEAK: 0.05 GB")
print("BUG in previous test: ive(v,z)=I_v(z)e^{-|z|}, I forgot the e^beta factor.")
def I(n,z): return ive(n,z)*np.exp(z)
def chi(j,t):
    s=np.sin(t); a=(2*j+1)*t
    return np.where(np.abs(s)>1e-14, np.sin(a)/np.where(np.abs(s)>1e-14,s,1.0), (2*j+1.0))
th=np.linspace(0.02,np.pi-0.02,401)
print()
print("=== CORRECTED:  sum_{n>=1} n * (2 I_n(b)/b) * chi_{(n-1)/2}(theta)  =?=  exp(b cos theta) ===")
for beta in (0.5,1.0,2.0,5.0,10.0,20.0):
    lhs=np.exp(beta*np.cos(th))
    rhs=np.zeros_like(th)
    for n in range(1,120):
        j=(n-1)/2.0
        rhs+= n*(2.0*I(n,beta)/beta)*chi(j,th)
    print("  beta=%-5.1f  max|rhs-lhs|=%.3e   rel=%.3e"%(beta,np.abs(rhs-lhs).max(),np.abs(rhs-lhs).max()/np.abs(lhs).max()))
print()
print("=== CONSEQUENCE: the SU(2) electric kernel is STRICTLY POSITIVE ===")
print("   K_1(g,g') = sum_j (2j+1) fhat_j chi_j(g^-1 g')  with fhat_j = 2 I_{2j+1}(beta_t)/beta_t > 0")
print("   => K_1(g,g') = exp( beta_t tr(g^-1 g')/2 )  >  0   for ALL g,g' , ALL beta_t>0")
for beta in (0.5,2.0,10.0):
    vals=[2.0*I(n,beta)/beta for n in (1,2,3,4,5,6)]
    print("   beta=%-5.1f  fhat_j (n=1..6) = %s   all>0? %s"%(beta,np.round(vals,10),all(v>0 for v in vals)))
print()
print("=== min of the kernel over theta ===")
for beta in (0.5,2.0,5.0,10.0):
    k=np.exp(beta*np.cos(th))
    print("   beta=%-5.1f : min K_1 = exp(-beta) = %.6e > 0"%(beta,k.min()))
