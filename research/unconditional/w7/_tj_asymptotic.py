import numpy as np
from scipy.special import ive
print("EST PEAK: 0.01 GB")
print("=== t_j(beta) = I_{j+1}(beta)/I_1(beta)  as beta -> infinity ===")
print("    claim: t_j(beta) = 1 - (j^2+2j)/(2 beta) + O(1/beta^2)")
print()
print("%-8s %-6s %-18s %-18s %-18s"%("beta","j","t_j","1-(j^2+2j)/(2b)","t_j - [1-(j^2+2j)/(2b)]"))
for beta in (10.0,50.0,200.0,1000.0):
    for j in (1,2,4,6):
        t=ive(j+1,beta)/ive(1,beta)
        pred=1-(j*j+2*j)/(2*beta)
        print("%-8.1f %-6d %-18.12f %-18.12f %-18.3e"%(beta,j,t,pred,t-pred))
    print()
print("=== check the O(1/beta^2) coefficient: (t_j - pred)*beta^2 ===")
for beta in (50.0,200.0,1000.0,5000.0):
    row=[]
    for j in (1,2,4,6):
        t=ive(j+1,beta)/ive(1,beta); pred=1-(j*j+2*j)/(2*beta)
        row.append((t-pred)*beta*beta)
    print("  beta=%-8.1f : %s"%(beta,np.round(row,6)))
print()
print("=== SO: K(prod of t_j) = 1 - (sum(j_i^2+2 j_i))/(2 beta) + O(1/beta^2) ===")
print("    => mu_1/mu_2 = 1 - Delta/(2 beta) + O(1/beta^2),  Delta = difference in sum(j^2+2j)")
print("    => m(beta->inf) = ln(mu_1/mu_2) ~ Delta/(2 beta)   [POLYNOMIAL 1/beta, not exponential]")
print()
print("=== consequence for (C2): m_lattice ~ 1/beta, a ~ exp(-beta/(8b0)) ===")
b0=22.0/(3*(4*np.pi)**2)
print("    m_phys = m_lattice/a ~ exp(beta/(8b0))/beta -> INFINITY  => TRIVIAL continuum limit")
print("    (1/(8b0) = %.6f)"%(1/(8*b0)))
for beta in (1.0,2.0,3.0):
    aL=np.exp(-beta/(8*b0))*beta**(-0.4214876)
    print("    beta=%.1f : m_lattice~1/beta=%.4f, a*Lambda=%.4e, m_phys/Lambda=%.4e"%(beta,1/beta,aL,(1/beta)/aL))

