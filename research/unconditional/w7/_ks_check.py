import numpy as np
from scipy.special import iv
print("EST PEAK: 0.05 GB")
print("=== test: -ln t_j  ~?= 2 j(j+1)/beta_t   (Kogut-Susskind electric form) ===")
for bt in (5.0,20.0,100.0):
    print("  beta_t=%-6.0f"%bt)
    for j in (0,1,2,3):
        tj=iv(2*j+1,bt)/iv(1,bt)
        lhs=-np.log(tj) if j>0 or True else 0.0
        rhs=2*j*(j+1)/bt
        if j==0: continue
        print("    j=%d : -ln t_j = %.10f   2j(j+1)/beta_t = %.10f   ratio = %.6f"%(j,lhs,rhs,lhs/rhs))
    print()
print("=== Delta_0 * beta_t  ->  4  (= 2*1*2, the j=1 Kogut-Susskind excitation) ===")
for bt in (5,10,20,50,100,200):
    D=-np.log(iv(3,bt)/iv(1,bt))
    print("  beta_t=%-5d Delta_0=%.10f  Delta_0*beta_t=%.8f"%(bt,D,D*bt))
print()
print("=== anisotropic identification: m_lattice = a_t * m_phys ; a_t = 2/beta_t ===")
print("  m_lattice ~ 4/beta_t  =>  m_phys = m_lattice / a_t = (4/beta_t)/(2/beta_t) = 2   => CONSTANT")
print("  => the model is CONSISTENT with a nontrivial continuum; my round-340 used the WRONG a.")
