import numpy as np
print("EST PEAK: 0.01 GB")
print("=== check fork4 R47 ?2 transport equation: where does the product go? ===")
print()
print("  their iteration (their ?2, first line):  m_j^2 = b^2 m_{j-1}^2 (1-r_j)")
print("  then they write:  m_0^2 = m_k^2 * prod(1-r_j) / b^{2k}")
print()
print("  === iterate directly ===")
b=2.0; m0=1.0; rs=[0.5,0.5,0.5]
m=m0
for j,r in enumerate(rs,1):
    m=np.sqrt(b**2*m**2*(1-r))
    print("   after j=%d : m_j = %.10f"%(j,m))
mk=m
prod=np.prod([1-r for r in rs])
k=len(rs)
print()
print("  m_%d = %.10f ; b^{2k} = %.1f ; prod(1-r_j) = %.6f"%(k,mk,b**(2*k),prod))
print("  CORRECT  m_0^2 = m_k^2/(b^{2k} prod) = %.10f  (should be 1.0)"%(mk**2/(b**(2*k)*prod)))
print("  fork4    m_0^2 = m_k^2 prod / b^{2k} = %.10f  (gives %.6f)"%(mk**2*prod/b**(2*k), np.sqrt(mk**2*prod/b**(2*k))))
print()
print("  => fork4's formula is WRONG: the product belongs in the DENOMINATOR.")
print()
print("  === and their Gaussian check cannot distinguish (prod=1) ===")
print("  r=0: correct -> m_0 = m_k/b^k ; fork4 -> m_0 = m_k/b^k   SAME  (that's why it passed)")
print()
print("  === so their ?3 self-reference collapses ===")
print("  with the CORRECT formula and b^k = 1/m_0 :")
print("     m_0^2 = m_k^2 / ((1/m_0^2) * prod)  =>  m_0^4 * prod = m_k^2")
print("     => m_0^2 = m_k / sqrt(prod)")
print()
print("  fork4 ?3 wrote m_0^4 = m_k^2 prod  (from the wrong sign).")
print()
for b_ in (2.0,):
    m0s=[]
    for pr in (0.9,0.5,0.1):
        # solve m_0^2 = m_k/sqrt(pr) with m_k ~ 1 (correlation length = 1 in coarse units)
        m0s.append((1.0/np.sqrt(pr))**0.5)
    print("  with m_k=1 :  m_0 = (1/sqrt(prod))^{1/2} :", ["%.6f"%v for v in m0s])
print()
print("  => m_0 grows as the product shrinks -- the CORRECT direction (loss of mass at")
print("     each step must be compensated).  fork4's version had m_0 shrink instead.")
