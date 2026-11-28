import numpy as np
print("EST PEAK: 0.01 GB")
print("=== dimensional bookkeeping: lattice quantities vs physical ===")
print("  sigma_lattice = sigma_phys * a^2 ;  m_lattice = m_phys * a")
print("  => m_lattice / sqrt(sigma_lattice) = (m_phys*a)/(sqrt(sigma_phys)*a) = m_phys/sqrt(sigma_phys)")
print("  => the ratio is a PURE NUMBER, independent of a  <-- key")
print()
creq = 1/(8*(11*2/(3*(4*np.pi)**2)))
sig_phys = 1.0; m_phys = 3.0    # arbitrary physical values (ratio is what matters)
print("%-8s %-14s %-14s %-16s %-14s"%("beta","a(beta)","m_lattice","sigma_lattice","m/sqrt(sigma)"))
for beta in (2,4,6,8,10):
    a = np.exp(-creq*beta)
    ml = m_phys*a
    sl = sig_phys*a*a
    print("%-8d %-14.4e %-14.4e %-16.4e %-14.10f"%(beta,a,ml,sl,ml/np.sqrt(sl)))
print()
print("=== same but with sigma_phys varying (ratio should track m_phys/sqrt(sigma_phys)) ===")
print("%-10s %-12s %-16s %s"%("m_phys","sigma_phys","m/sqrt(sigma)","check"))
for mp,sp in [(1.0,1.0),(3.0,1.0),(3.0,4.0),(0.5,9.0)]:
    a=np.exp(-creq*6.0)
    print("%-10.2f %-12.2f %-16.10f %s"%(mp,sp,(mp*a)/np.sqrt(sp*a*a), "= m/sqrt(sigma) ? %s"%(abs((mp*a)/np.sqrt(sp*a*a)-mp/np.sqrt(sp))<1e-12)))
print()
print("=== consistency with GAP-2's exponential rate ===")
print("  m_lattice ~ a^1 ,  sqrt(sigma_lattice) ~ a^1  =>  ratio ~ a^0 = O(1)  => CLAY")
print("  if sigma_lattice ~ a^2 (area law) then sqrt ~ a^1 : ratio finite iff m_lattice ~ a^1")
print("  => GAP-2  <=>  m_lattice has the SAME power of a as sqrt(sigma_lattice)")
